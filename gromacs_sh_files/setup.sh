#!/usr/bin/env bash
# Dr R. J. Mandle, University of Leeds. Prepare one pure LC simulation.
set -euo pipefail
export LC_ALL=C
script=$(readlink -f -- "${BASH_SOURCE[0]}" 2>/dev/null || printf '%s' "${BASH_SOURCE[0]}")
script_dir=$(cd -P -- "$(dirname -- "$script")" && pwd)
# shellcheck source=workflow.sh
source "$script_dir/workflow.sh"

usage() {
    cat <<'HELP'
Usage: bash setup.sh -n COUNT -b EDGE [-t TRIES] [-k K] [-v MODULE] [-e] [-s]
       bash setup.sh -f eq|ef|md [-e] [-k K] [-v MODULE] [-s]
  -n NUMBER   Molecules to insert from one matched *_GMX.gro/.top/.itp set
  -b EDGE     Cubic box edge in nm
  -t TRIES    Insertion attempts per molecule (default 100)
  -k K        Production and optional poling temperature (default from MD1.mdp)
  -v MODULE   GROMACS module (default gromacs, or gmx on PATH without modules)
  -e          Add electric-field poling after NPT
  -f STAGE    Start at em (default), eq (NVT), ef (needs -e), or md (production)
  -s          Prepare inputs and submit.sh only. No SLURM submission.
  --maxwarn N Allow N grompp warnings (default 0)
  -h, --help  Print this help
Run in the simulation directory. Without -s this submits the job chain.
HELP
}

nmols='' box='' tries=100 temperature='' version=gromacs start=em
field=0 setup_only=0 maxwarn=0
while (( $# )); do
    case $1 in
        -n|-b|-t|-k|-v|-f|--maxwarn)
            (( $# >= 2 )) && [[ -n $2 ]] || die "Missing value after $1"
            case $1 in
                -n) nmols=$2 ;; -b) box=$2 ;; -t) tries=$2 ;;
                -k) temperature=$2 ;; -v) version=$2 ;; -f) start=$2 ;;
                --maxwarn) maxwarn=$2 ;;
            esac
            shift 2 ;;
        -e) field=1; shift ;;
        -s) setup_only=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) die "Unknown option $1. Run setup.sh -h." ;;
    esac
done

# Change only the count token of a single-species ACPYPE [ molecules ] row.
# Do not alter atom parameters, defaults, directives or numeric comments.
write_topology() {
    awk -v n="$nmols" '
        {
            raw=$0
            s=$0
            sub(/;.*/, "", s)
            if (s ~ /^[[:space:]]*\[/) {
                gsub(/[[:space:]]/, "", s)
                active=(tolower(s)=="[molecules]")
            } else if (active && s !~ /^[[:space:]]*$/) {
                if (NF<2 || s !~ /^[[:space:]]*[^#[:space:]]+([[:space:]]+)[0-9]+[[:space:]]*$/) {
                    bad=1
                } else {
                    match(s, /^[[:space:]]*[^[:space:]]+[[:space:]]+/)
                    left=RLENGTH
                    match(substr(s,left+1), /^[0-9]+/)
                    raw=substr(raw,1,left) n substr(raw,left+RLENGTH+1)
                    rows++
                }
            }
            print raw
        }
        END { if (rows!=1 || bad) exit 1 }' "$1" > "$2" ||
        die 'Expected exactly one explicit species in [ molecules ].'
}

prepare_box() {
    local structures=(./*_GMX.gro) tops=(./*_GMX.top) stem atoms total
    (( ${#structures[@]} == 1 && ${#tops[@]} == 1 )) ||
        die 'Place exactly one ACPYPE structure and matching topology in this directory.'
    stem=${structures[0]%.gro}
    [[ ${tops[0]} == "$stem.top" ]] || die 'The ACPYPE structure and topology basenames differ.'
    need_file "$stem.gro"
    need_file "$stem.top"
    need_file "$stem.itp"
    atoms=$(awk 'NR==2 {print $1; exit}' "$stem.gro")
    [[ $atoms =~ ^[1-9][0-9]*$ ]] || die "Invalid atom count in $stem.gro"
    write_topology "$stem.top" "$inputs/topology.top"
    load_gromacs "$version"
    gmx insert-molecules -ci "$stem.gro" -nmol "$nmols" -rot xyz \
        -box "$box" "$box" "$box" -o "$inputs/simubox.gro" -try "$tries"
    need_file "$inputs/simubox.gro"
    total=$(awk 'NR==2 {print $1; exit}' "$inputs/simubox.gro")
    [[ $total == "$((atoms * nmols))" ]] ||
        die "Incomplete insertion: expected $((atoms * nmols)) atoms, got $total. Increase -b or -t."
    # Both are in a new directory on this filesystem. Hard links publish
    # the checked pair without replacing pre-existing or concurrent files.
    ln -- "$inputs/simubox.gro" simubox.gro
    ln -- "$inputs/topology.top" topology.top
    rm -- "$inputs/simubox.gro" "$inputs/topology.top"
}

# Executed on the compute node. Some ACPYPE topologies use POSRES_LIG
# or no restraints. Retry only the specific unused POSRES warning, with
# the same warning limit, retaining both inputs and logs for inspection.
preprocess() {
    local mdp=$1 prefix=$2
    shift 2
    if gmx grompp -f "$mdp" "$@" > "$prefix.log" 2>&1; then
        cat "$prefix.log"
        return 0
    fi
    cat "$prefix.log" >&2
    if grep -q 'but were not used in the topology' "$prefix.log" &&
       grep -Eq '^[[:space:]]+POSRES[[:space:]]*$' "$prefix.log" &&
       grep -Eq '^[[:space:]]*define[[:space:]]*=[[:space:]]*-DPOSRES[[:space:]]*(;|$)' "$mdp"; then
        echo 'GROMACS reported unused POSRES. Retrying without that unused macro.' >&2
        sed -E '/^[[:space:]]*define[[:space:]]*=[[:space:]]*-DPOSRES[[:space:]]*(;|$)/s/^/; /' \
            "$mdp" > "$prefix.no-posres.mdp"
        gmx grompp -f "$prefix.no-posres.mdp" "$@" 2>&1 | tee "$prefix.retry.log"
    else
        return 1
    fi
}

# grompp must run after the preceding mdrun has produced its coordinates.
stage() {
    local number=$1 base=$2 runner=$3 gro=$4
    shift 4
    local tag=GROMPP$number mdp="$inputs/$base.mdp"
    local args=(-c "$gro" -p topology.top -o testbox.tpr -po "$inputs/$tag.out.mdp" -maxwarn "$maxwarn")
    case $number in 5|6) args+=(-r "$gro") ;; esac
    case $number in 6|efield|7) args+=(-t state.cpt) ;; esac
    write_mdp "$templates/$base.mdp" "$mdp" "$@"
    {
        cat <<'SLURM'
#!/bin/bash
#SBATCH --time=00:05:00
#SBATCH --cpus-per-task=1
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
SLURM
        job_environment
        declare -f preprocess
        printf 'preprocess'
        printf ' %q' "$mdp" "$inputs/$tag" "${args[@]}"
        printf '\n'
    } > "$inputs/$tag.sh"
    bash -n "$inputs/$tag.sh"
    plan_job "${label}_$tag" "$PWD" "$inputs/$tag.sh" "$link"
    link=afterok
    plan_job "${label}_${runner}_$number" "$PWD" "$inputs/$runner.sh" afterok
}

shopt -s nullglob
case $start in
    em)
        [[ $nmols =~ ^[1-9][0-9]*$ ]] && positive "$box" && [[ $tries =~ ^[1-9][0-9]*$ ]] ||
            die 'Use -n positive_count -b positive_edge_nm and a positive integer -t.'
        for file in simubox.gro topology.top confout.gro state.cpt testbox.tpr; do
            [[ ! -e $file && ! -L $file ]] || die "$file already exists. Use a fresh directory or an appropriate -f restart."
        done ;;
    eq|ef|md)
        [[ $start != ef || $field == 1 ]] || die 'Use -f ef -e to pole, or -f md to skip the field.'
        [[ $start != md || $field == 0 ]] || die 'Use -f ef -e to include the field before production.'
        need_file confout.gro
        need_file topology.top
        if [[ $start != eq ]]; then need_file state.cpt; fi ;;
    *) die '-f must be em, eq, ef or md.' ;;
esac
find_templates
if [[ -z $temperature ]]; then
    temperature=$(awk -F '[=;]' 'tolower($1) ~ /^[[:space:]]*ref[-_]t[[:space:]]*$/ {
        gsub(/[[:space:]]/, "", $2); print $2
    }' "$templates/MD1.mdp")
fi
positive "$temperature" || die 'Supply a positive temperature in kelvin with -k.'
inputs=$(mktemp -d "$PWD/gmx_inputs.XXXXXXXX")
printf 'Run inputs: %s\nProduction: %s K\n' "$inputs" "$temperature"
label=${PWD##*/}
label=${label//[^A-Za-z0-9_.-]/_}
link=first
begin_plan "$inputs"
make_worker "$workers/GPU_update.sh" "$inputs/GPU.sh" testbox.tpr
if [[ $start == em ]]; then
    make_worker "$workers/CPU.sh" "$inputs/CPU.sh" testbox.tpr
    stage 1 energymin_1000 CPU simubox.gro
    stage 2 energymin_100 CPU confout.gro
    stage 3 energymin_10 CPU confout.gro
    stage 4 energymin_1 CPU confout.gro
fi
if [[ $start == em || $start == eq ]]; then
    stage 5 equil_nvt GPU confout.gro gen-vel=yes gen-temp=600 continuation=no
    stage 6 equil_npt GPU confout.gro gen-vel=no continuation=yes
fi
if (( field )); then
    stage efield efield GPU confout.gro "ref-t=$temperature" gen-vel=no continuation=yes
fi
stage 7 MD1 GPU confout.gro "ref-t=$temperature" gen-vel=no continuation=yes
if [[ $start == em ]]; then prepare_box; fi
finish_plan
