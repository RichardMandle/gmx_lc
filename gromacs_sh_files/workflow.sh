#!/usr/bin/env bash
# shellcheck disable=SC2154
# Shared functions for setup.sh and t_sweep_setup.sh. Sourced at preparation
# time only. SLURM copies job scripts to its spool, so jobs are self-contained.

# maxwarn and setup_only are set by the caller. The saved plan defines ledger.
die() { printf 'Error: %s\n' "$*" >&2; exit 1; }
need_file() { [[ -f $1 && -r $1 && -s $1 ]] || die "Missing, empty or unreadable file: $1"; }
positive() { [[ $1 =~ ^[0-9]+([.][0-9]+)?$ && $1 =~ [1-9] ]]; }

find_templates() {
    # A checkout, a flat install in ~/gromacs_sh_files, or explicit overrides.
    workers=${GMX_SH_DIR:-$script_dir}
    templates=${GMX_MDP_DIR:-$script_dir/../gromacs_mdp}
    if [[ ! -d $templates && -z ${GMX_MDP_DIR:-} ]]; then
        templates=$script_dir/gromacs_mdp
        [[ -d $templates ]] || templates=$HOME/gromacs_mdp
    fi
    if [[ ! -f $workers/GPU_update.sh && -z ${GMX_SH_DIR:-} ]]; then
        workers=$script_dir/gromacs_sh_files
        [[ -f $workers/GPU_update.sh ]] || workers=$HOME/gromacs_sh_files
    fi
    [[ -d $templates && -d $workers ]] || die 'Check GMX_MDP_DIR and GMX_SH_DIR.'
    [[ $maxwarn =~ ^[0-9]+$ ]] || die '--maxwarn requires a nonnegative integer.'
    [[ -n $version && $version != -* ]] || die 'Invalid GROMACS module name.'
    need_file "$templates/MD1.mdp"
    need_file "$workers/GPU_update.sh"
}

load_gromacs() {
    if type module >/dev/null 2>&1; then
        module unload gromacs 2>/dev/null || true
        module load "$1" || return 1
    fi
    command -v gmx >/dev/null || { echo 'Cannot find gmx on PATH.' >&2; return 1; }
}

# Only operate on a fresh output file. Accept ref_t or ref-t, spaces and
# inline comments. A duplicate or missing active key is an error.
write_mdp() {
    local source=$1 target=$2
    shift 2
    need_file "$source"
    awk -v changes="$*" '
        BEGIN {
            count=split(changes, opts, " ")
            for (i=1; i<=count; i++) {
                split(opts[i], pair, "=")
                values[pair[1]]=pair[2]
            }
        }
        {
            key=tolower($0)
            sub(/=.*/, "", key)
            gsub(/[ \t]/, "", key)
            gsub(/_/, "-", key)
            # A disabled generator needs no temperature or seed. Suppress
            # the old 1 K setting and misleading comments in the run copy.
            if ("gen-vel" in values && values["gen-vel"]=="no" && (key=="gen-temp" || key=="gen-seed")) next
            if (index($0,"=") && key in values) {
                hits[key]++
                comment=index($0,";") ? " " substr($0,index($0,";")) : ""
                if (key=="gen-vel" || key=="continuation") comment=""
                line=substr($0,1,index($0,"="))
                print line " " values[key] comment
            } else print
        }
        END {
            for (key in values) if (hits[key]!=1) {
                print "Expected one active " key " in " FILENAME > "/dev/stderr"
                exit 1
            }
        }' "$source" > "$target"
}

# Preserve local CPU/GPU flags and resource requests. Replace only the
# stock module commands and the ambiguous *.tpr in the generated job copy.
make_worker() {
    local template=$1 out=$2 tpr=$3
    need_file "$template"
    grep -Eq '^[[:space:]]*gmx[[:space:]]+mdrun[[:space:]].*-s[[:space:]]+[*]\.tpr' "$template" ||
        die "Expected a gmx mdrun -s *.tpr command in $template"
    {
        echo '#!/bin/bash'
        # Without --mail-user SLURM sends to the submitting user. It does
        # not expand a literal $USER in a #SBATCH directive.
        awk '/^#SBATCH/ && !/--mail-user=\$USER[[:space:]]*$/ {print}' "$template"
        job_environment
        awk -v tpr="$tpr" '
            /^#!/ || /^#SBATCH/ || /^[[:space:]]*module[[:space:]]+(unload|load)[[:space:]]+gromacs/ {next}
            /^[[:space:]]*gmx[[:space:]]+mdrun/ {sub(/[*]\.tpr/,tpr)}
            {print}' "$template"
    } > "$out"
    bash -n "$out"
}

job_environment() {
    echo 'set -eo pipefail'
    declare -f load_gromacs
    printf 'load_gromacs %q\n' "$version"
}

# Used in the saved submission plan. Fail closed if sbatch fails, returns an
# unexpected ID or the plan has already started. Never cancel accepted jobs.
submit_job() {
    local name=$1 dir=$2 file=$3 link=$4 reply id dep=
    local args=(--parsable --chdir="$dir" --job-name="$name")
    if [[ $link == afterok ]]; then
        dep=$previous
        [[ -n $dep ]] || { echo 'Missing predecessor job ID' >&2; return 1; }
        args+=("--dependency=afterok:$dep" --kill-on-invalid-dep=yes)
    fi
    if ! reply=$(sbatch "${args[@]}" "$file"); then
        echo "Submission failed for $name. Inspect $ledger before resubmitting." >&2
        return 1
    fi
    if [[ ! $reply =~ ^([1-9][0-9]*)(\;[^[:space:]\;]+)?$ ]]; then
        printf 'Unexpected sbatch response for %s: %s. Check squeue before retrying.\n' "$name" "$reply" >&2
        return 1
    fi
    id=${BASH_REMATCH[1]}
    previous=$id
    printf '%s\t%s\t%s\t%s\n' "$id" "$name" "$dep" "$dir" >> "$ledger"
    printf 'Submitted %s as %s\n' "$name" "$id"
}

begin_plan() {
    plan=$1/.submit.pending
    {
        echo '#!/bin/bash'
        echo 'set -euo pipefail'
        printf 'cd %q\n' "$PWD"
        printf 'ledger=%q\n' "$1/jobs.tsv"
        cat <<'SUBMIT'
command -v sbatch >/dev/null || { echo 'sbatch is unavailable.' >&2; exit 1; }
( set -C; printf 'job_id\tjob_name\tafterok\tdirectory\n' > "$ledger" ) ||
    { echo "Plan already started. Check $ledger." >&2; exit 1; }
previous=
SUBMIT
        declare -f submit_job
    } > "$plan"
}

plan_job() {
    printf 'submit_job %q %q %q %q\n' "$1" "$2" "$3" "$4" >> "$plan"
}

finish_plan() {
    bash -n "$plan"
    mv -- "$plan" "${plan%/*}/submit.sh"
    plan=${plan%/*}/submit.sh
    printf 'Prepared submission plan: %q\n' "$plan"
    if (( setup_only )); then
        printf 'No jobs submitted. To submit after review: bash %q\n' "$plan"
    else
        bash "$plan"
    fi
}
