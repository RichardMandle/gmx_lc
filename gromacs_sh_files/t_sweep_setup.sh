#!/usr/bin/env bash
# Independent production branches from one equilibrated configuration.
set -euo pipefail
export LC_ALL=C
script=$(readlink -f -- "${BASH_SOURCE[0]}" 2>/dev/null || printf '%s' "${BASH_SOURCE[0]}")
script_dir=$(cd -P -- "$(dirname -- "$script")" && pwd)
# shellcheck source=workflow.sh
source "$script_dir/workflow.sh"

usage() {
    cat <<'HELP'
Usage: bash t_sweep_setup.sh [-tmin 300] [-tmax 550] [-tstep 25] [-s]
       [-gro confout.gro] [-top topology.top] [-cpt state.cpt | --no-cpt]
       [-v gromacs] [--maxwarn 0]
  Temperatures in kelvin, step > 0. Include tmax if the step reaches it.
  -s         Prepare all TPRs and a submission plan, without submitting.
  -gro FILE  Starting structure. Specify -cpt explicitly for a custom GRO.
  -top FILE  Starting topology. Its includes must be accessible to grompp.
  -cpt FILE  Read this checkpoint. An explicit file must exist.
  --no-cpt   Use the coordinates and velocities in the GRO.
  -v MODULE  GROMACS module, or use gmx on PATH without a module system.
  --maxwarn N  Number of grompp warnings to permit (default 0).
Each independent branch uses T_<kelvin>/topol.tpr. Existing paths are protected.
HELP
}

tmin=300 tmax=550 tstep=25 version=gromacs setup_only=0 maxwarn=0
gro=confout.gro top=topology.top checkpoint='' cpt_mode=auto
while (( $# )); do
    case $1 in
        -tmin|-tmax|-tstep|-v|-gro|-top|-cpt|--maxwarn)
            (( $# >= 2 )) && [[ -n $2 ]] || die "Missing value after $1"
            case $1 in
                -tmin) tmin=$2 ;; -tmax) tmax=$2 ;; -tstep) tstep=$2 ;;
                -v) version=$2 ;; -gro) gro=$2 ;; -top) top=$2 ;;
                -cpt)
                    [[ $cpt_mode == auto ]] || die 'Choose just one checkpoint option.'
                    checkpoint=$2; cpt_mode=explicit ;;
                --maxwarn) maxwarn=$2 ;;
            esac
            shift 2 ;;
        --no-cpt)
            [[ $cpt_mode == auto ]] || die 'Choose just one checkpoint option.'
            cpt_mode=none; shift ;;
        -s) setup_only=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *) die "Unknown option $1. Run t_sweep_setup.sh -h." ;;
    esac
done

if ! positive "$tmin" || ! positive "$tmax" || ! positive "$tstep"; then
    die 'Use positive decimal numbers for -tmin, -tmax and -tstep.'
fi
awk -v low="$tmin" -v high="$tmax" 'BEGIN {exit !(low+0 <= high+0)}' ||
    die '-tmin must not exceed -tmax.'
find_templates
need_file "$gro"
need_file "$top"
if [[ $cpt_mode == auto && $gro == confout.gro && -e state.cpt ]]; then
    checkpoint=state.cpt
fi
state=()
continuation=no
if [[ -n $checkpoint ]]; then
    need_file "$checkpoint"
    state=(-t "$checkpoint")
    continuation=yes
    printf 'Reading coordinates and velocities from %s\n' "$checkpoint"
else
    echo "No checkpoint. Using $gro directly. Check that it contains velocities." >&2
fi

# Preflight all names before preparing or submitting anything. mkdir without
# -p also protects against another sweep claiming a temperature concurrently.
temperatures=$(seq "$tmin" "$tstep" "$tmax")
[[ -n $temperatures ]] || die 'Empty sweep.'
while read -r temp; do
    [[ ! -e T_$temp && ! -L T_$temp ]] || die "T_$temp already exists. Use a fresh sweep directory."
done <<< "$temperatures"

load_gromacs "$version"
inputs=$(mktemp -d "$PWD/sweep_inputs.XXXXXXXX")
make_worker "$workers/GPU_update.sh" "$inputs/GPU.sh" topol.tpr
begin_plan "$inputs"
while read -r temp; do
    dir="T_$temp"
    mkdir -- "$dir"
    printf 'Preparing %s at %s K\n' "$dir" "$temp"
    write_mdp "$templates/MD1.mdp" "$dir/MD1.mdp" "ref-t=$temp" gen-vel=no "continuation=$continuation"
    # Run from the topology's usual working directory. All generated files
    # belong to this temperature, including the processed MDP and log.
    if ! gmx grompp -f "$dir/MD1.mdp" -c "$gro" -p "$top" "${state[@]}" \
         -o "$dir/topol.tpr" -po "$dir/mdout.mdp" -maxwarn "$maxwarn" \
         > "$dir/grompp.log" 2>&1; then
        cat "$dir/grompp.log" >&2
        die "Failed at $temp K. No jobs submitted. Inspect $dir/grompp.log."
    fi
    need_file "$dir/topol.tpr"
    plan_job "T$temp" "$PWD/$dir" "$inputs/GPU.sh" independent
done <<< "$temperatures"
finish_plan
