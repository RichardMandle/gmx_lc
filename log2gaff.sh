#!/usr/bin/env bash
# Build a neutral singlet from a Gaussian RESP log or a charged GAFF MOL2.
set -e
usage() {
    cat <<'HELP'
Usage: bash log2gaff.sh -i input.log [-o output.mol2] [-si]
       bash log2gaff.sh -i charged.mol2 [-si]
  -si, --silane    Use the GAFF2 tetraalkylsilane extension and LC-FF.
  --lj FILE        Override the si/ci MASS and NONBON file in silane mode.
  --topology-test  Permit zero-charge test MOL2 input in silane mode only.
HELP
}
fail() { printf '%s\n' "$*" >&2; exit 2; }
input=
out=
silane=0
extra=()
while (( $# )); do
    case "$1" in
        -i|--input)  input=${2:?Missing input}; shift 2 ;;
        -o|--output) out=${2:?Missing output}; shift 2 ;;
        -si|--silane) silane=1; shift ;;
        --lj) extra+=(--lj "${2:?Missing LJ file}"); shift 2 ;;
        --topology-test) extra+=(--topology-test); shift ;;
        -h|--help) usage; exit 0 ;;
        *) fail "Unknown option $1" ;;
    esac
done
[[ -n $input && -f $input ]] || { usage >&2; exit 2; }
(( silane || ${#extra[@]} == 0 )) || fail 'The LJ and topology-test options require -si.'
if ! command -v antechamber >/dev/null && type module &>/dev/null; then
    module add ambertools
fi
# Prefer the checkout. Also support the original flat ~/py_files installation.
root=$(python -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve().parent)' "${BASH_SOURCE[0]}")
scripts="$root/gromacs"
if [[ ! -f "$scripts/gaff_lcff.py" ]]; then scripts="$root"; fi
if [[ ! -f "$scripts/gaff_lcff.py" ]]; then scripts="$HOME/py_files"; fi
[[ -f "$scripts/gaff_lcff.py" ]] || fail 'Cannot locate gaff_lcff.py.'

case "$input" in
    *.mol2)
        [[ -z $out ]] || fail 'Use -o only when converting a Gaussian log.'
        out=$input
        ;;
    *)
        out=${out:-${input%.log}.mol2}
        [[ $out == *.mol2 ]] || fail 'Choose an output name ending in .mol2.'
        [[ ! -e $out ]] || fail "$out exists. Pass it to -i to reuse it or choose a new -o."
        ;;
esac
base=$(basename "$out" .mol2)
[[ $base =~ ^[a-zA-Z0-9_][a-zA-Z0-9_.-]*$ ]] || fail 'Use a simple MOL2 basename.'
folder="${base}.acpype"
[[ ! -e $folder ]] || fail "$folder exists. Use a new working directory or basename."

if [[ $input != *.mol2 ]]; then
    # Keep Antechamber scratch files separate from other calculations.
    tmp=$(mktemp -d)
    trap 'rm -rf -- "$tmp"' EXIT
    ln -s "$(cd "$(dirname "$input")" && pwd)/$(basename "$input")" "$tmp/input.log"
    options=()
    
    if (( silane )); then
    options+=(-at gaff2 -dr no)
    fi
    
    (cd "$tmp" && antechamber -i input.log -fi gout -o output.mol2 -fo mol2 \
        -c resp -nc 0 -m 1 -rn MOL "${options[@]}")
    [[ -s "$tmp/output.mol2" ]] || fail 'Antechamber produced no MOL2.'
    cp "$tmp/output.mol2" "$out"
fi
if (( silane )); then
    python "$scripts/silane.py" "$out" --base gaff2 --lcff -o "$folder" "${extra[@]}"
else
    acpype -i "$out" -c user -b "$base"
    python "$scripts/gaff_lcff.py" "$folder/${base}_GMX.itp"
fi
printf 'GROMACS files in %s\n' "$folder"
