#!/usr/bin/env python3
"""retype one neutral tetraalkylsilane MOL2 and build Amber and GROMACS files.

starts after Antechamber has generated a GAFF-typed, charged MOL2 with all H.
"""

import argparse
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from math import fsum, isclose, isfinite
from pathlib import Path

from gaff_lcff import apply, rows

HERE = Path(__file__).resolve().parent
FRCMOD_DIR = HERE / "gaff_frcmod_files"


def check(ok, why):
    if not ok:
        raise ValueError(why)


def rounding_limit(n_atoms):
    """Largest neutral MOL2 residue from rounding each charge to six places."""
    return min(0.0002, n_atoms * 5e-7 + 1e-10)


def retype(data, test=False):
    lines = data.splitlines(keepends=True)
    atoms, bonds, section = {}, {}, ""
    by_atom = defaultdict(set)
    for n, line in enumerate(lines):
        if line.strip().startswith("@<TRIPOS>"):
            section = line.strip()[9:]
            continue
        t = line.split()
        if not t or t[0].startswith("#"):
            continue
        if section == "ATOM":
            check(len(t) >= 9, "Expected a charged Antechamber MOL2 with explicit hydrogens")
            i = int(t[0])
            check(i not in atoms, "Duplicate atom ID or multiple molecules")
            atoms[i] = (n, t[5], float(t[8]))
        elif section == "BOND":
            i, j = map(int, t[1:3])
            check(i != j and j not in by_atom[i], "Invalid bond list")
            by_atom[i].add(j)
            by_atom[j].add(i)
            bonds[i, j] = bonds[j, i] = t[3]
    check(
        list(atoms) == list(range(1, len(atoms) + 1)) and atoms and set(by_atom) == set(atoms),
        "Expected one connected MOL2 with contiguous atom indices starting at 1",
    )
    types = {i: v[1] for i, v in atoms.items()}
    q = {i: v[2] for i, v in atoms.items()}
    check(all(map(isfinite, q.values())), "Non-finite charge in MOL2")
    check(
        abs(fsum(q.values())) <= rounding_limit(len(q)),
        "Expected a neutral molecule within six-decimal MOL2 rounding error",
    )
    check(
        any(q.values()) or test,
        "All charges are zero. Use a charged MOL2 or --topology-test for the examples.",
    )
    si = [i for i, t in types.items() if t in ("Si", "si", "Si.3")]
    check(len(si) == 1, "Expected exactly one silicon with atom type Si, si or Si.3")
    s = si[0]
    alpha = by_atom[s]
    check(
        len(alpha) == 4 and all(types[i] in ("c3", "ci") and bonds[s, i] == "1" for i in alpha),
        "Requires four single-bonded alkyl carbons on silicon",
    )
    check(all(t != "ci" or i in alpha for i, t in types.items()), "Unexpected existing ci type")
    reached, todo = set(), [s]
    while todo:
        i = todo.pop()
        if i not in reached:
            reached.add(i)
            todo.extend(by_atom[i] - reached)
    check(reached == set(atoms), "Disconnected fragments in MOL2")
    types[s] = "si"
    for i in alpha:
        types[i] = "ci"
    for i in alpha:
        neighbours = by_atom[i] - {s}
        kinds = Counter(types[j] for j in neighbours)
        check(
            len(neighbours) == 3
            and kinds["hc"] >= 2
            and kinds["hc"] + kinds["c3"] == 3
            and all(bonds[i, j] == "1" for j in neighbours),
            f"Atom {i} is outside the CH3 or CH2–alkyl subset. Adjacent types {dict(kinds)}",
        )
        for j in neighbours:
            if types[j] != "c3":
                continue
            check(
                len(by_atom[j]) == 4 and all(bonds[j, k] == "1" for k in by_atom[j]),
                f"Inspect the carbon at {j} for unsaturation or missing H",
            )
            for k in sorted(by_atom[j] - {i}):
                check(
                    types[k] in ("c3", "hc"),
                    f"Missing angle ci-c3-{types[k]} at {i}-{j}-{k}. "
                    "For O–CH2–CH2–Si, both os-c3-ci and h1-c3-ci need review.",
                )
    for i in alpha | {s}:
        n = atoms[i][0]
        span = list(re.finditer(r"\S+", lines[n]))[5]
        lines[n] = lines[n][: span.start()] + types[i] + lines[n][span.end() :]
    return "".join(lines), types, q


def run(path, args, log):
    p = subprocess.run(args, cwd=path, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    (path / log).write_text(p.stdout)
    check(
        p.returncode == 0
        and "ERROR:" not in p.stdout
        and "Error!" not in p.stdout
        and "FATAL" not in p.stdout,
        f"{args[0]} failed. Inspect {path / log}",
    )
    return p.stdout


def check_charges(charges, actual):
    """Allow only six-decimal output rounding and ACPYPE's neutralisation rule."""
    check(charges.keys() == actual.keys(), "Missing or extra atom charges")
    tolerance = 5.1e-7  # six decimal places plus AMBER prmtop conversion noise
    if all(abs(actual[i] - q) <= tolerance for i, q in charges.items()):
        return
    # ACPYPE balanceCharges splits the residual among atoms with the same
    # signed extremal charge. A tie between +q and -q goes to +q.
    residual = fsum(charges.values())
    extreme = max(charges.values(), key=lambda q: (abs(q), q))
    count = sum(q == extreme for q in charges.values())
    check(
        abs(residual) <= rounding_limit(len(charges)),
        "Charge imbalance exceeds MOL2 rounding error",
    )
    for i, q in charges.items():
        expected = q - residual / count if q == extreme else q
        check(
            abs(actual[i] - expected) <= tolerance,
            f"Unexpected partial charge at atom {i}: expected {expected:.8f}, got {actual[i]}",
        )


def verify(text, types, charges):
    """Check all Si-centred bonds and each of the nine proper paths per centre pair."""
    records = list(rows(text))
    actual = {int(t[0]): t[1] for _, b, t in records if b == "atoms"}
    check(actual == types, "Atom order or types changed during conversion")
    qs = {int(t[0]): float(t[6]) for _, b, t in records if b == "atoms"}
    check_charges(charges, qs)
    match = {frozenset(("si", "ci")): 0.705, frozenset(("ci", "c3")): 1.156}
    targets, seen = {}, defaultdict(set)
    for _, block, t in records:
        if block == "bonds":
            ij = tuple(sorted(map(int, t[:2])))
            bond = frozenset(types[i] for i in ij)
            if bond in match:
                targets[ij] = match[bond] * 4.184 / 9
                if "si" in bond:
                    check(
                        abs(float(t[3]) - 0.1884) < 1e-6
                        and isclose(float(t[4]), 186849.072, rel_tol=4e-5),
                        "Unexpected Si-C bond parameters",
                    )
    check(
        sum(types[i] == "si" or types[j] == "si" for i, j in targets) == 4,
        "Expected four Si-C bonds",
    )
    for _, block, t in records:
        if block != "dihedrals" or t[4] in ("2", "4"):
            continue
        quartet = tuple(map(int, t[:4]))
        key = tuple(sorted(quartet[1:3]))
        if key not in targets:
            continue
        check(
            t[4] in ("1", "9")
            and float(t[5]) == 0
            and float(t[7]) == 3
            and abs(float(t[6]) - targets[key]) < 6e-6,
            f"Unexpected torsion at {quartet}",
        )
        q = min(quartet, quartet[::-1])
        check(q not in seen[key], f"Duplicate torsion at {quartet}")
        seen[key].add(q)
    check(
        all(len(seen[p]) == 9 for p in targets),
        "Expected nine paths for every si-ci and ci-c3 bond",
    )
    return len(targets) * 9


def build(a):
    name = a.mol2.stem
    check(re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", name), "Use a simple MOL2 filename")
    typed, types, q = retype(a.mol2.read_text(), a.topology_test)
    bonded = FRCMOD_DIR / "dong_alkyl.frcmod"
    for source in (bonded, a.lj):
        check(source.is_file(), f"Missing parameter file: {source}")
    dest = (a.out or Path(name + ".silane")).resolve()
    dest.mkdir(parents=True, exist_ok=False)
    (dest / "typed.mol2").write_text(typed)
    shutil.copyfile(bonded, dest / "dong_alkyl.frcmod")
    shutil.copyfile(a.lj, dest / "lj.frcmod")
    print("LJ source", a.lj)
    leap = f"""source leaprc.{a.base}
addAtomTypes {{
    {{ "si" "Si" "sp3" }}
    {{ "ci" "C"  "sp3" }}
}}
loadAmberParams lj.frcmod
loadAmberParams dong_alkyl.frcmod
mol = loadMol2 typed.mol2
check mol
saveAmberParm mol mol.prmtop mol.inpcrd
quit
"""
    (dest / "build.in").write_text(leap)
    result = run(dest, ["tleap", "-s", "-f", "build.in"], "tleap.log")
    check(
        "Errors = 0" in result and "missing parameters" not in result.lower(),
        f"Inspect {dest / 'tleap.log'} before continuing",
    )
    print(result.strip().splitlines()[-1])
    run(dest, ["acpype", "-p", "mol.prmtop", "-x", "mol.inpcrd", "-b", name], "conversion.log")
    topfiles = list(dest.glob("**/*_GMX.top"))
    check(len(topfiles) == 1, f"Expected one ACPYPE topology. Inspect {dest / 'conversion.log'}")
    raw = topfiles[0]
    text = raw.read_text()
    n = verify(text, types, q)
    if abs(fsum(q.values())) > 5e-7:
        print(f"MOL2 rounding residual {fsum(q.values()):+.8f} e. Checked ACPYPE output charges.")
    if a.lcff:
        text, report, counts = apply(text, silane=True)
        print("LC-FF matches", counts)
        (dest / "lcff_changes.txt").write_text("\n".join(report) + "\n")
        verify(text, types, q)
    print("Verified", len(types), "atoms and charges, four Si-C bonds and", n, "torsion paths")
    first = re.search(r"(?im)^\s*\[\s*atomtypes\s*\]", text)
    last = re.search(r"(?im)^\s*\[\s*system\s*\]", text)
    check(first and last and first.start() < last.start(), "Expected a self-contained ACPYPE .top")
    flag = (
        "; TOPOLOGY TEST ONLY. Do not simulate with placeholder charges.\n"
        if a.topology_test
        else ""
    )
    note = flag + f"; {a.base} + Dong alkyl terms + {a.lj.name}. LC-FF={a.lcff}\n"
    check(raw.parent != dest, "Unexpected ACPYPE output location")
    itp = name + "_GMX.itp"
    (dest / itp).write_text(note + text[first.start() : last.start()].strip() + "\n")
    (dest / (name + "_GMX.top")).write_text(
        note
        + text[: first.start()].rstrip()
        + f'\n\n#include "{itp}"\n\n'
        + text[last.start() :].lstrip()
    )
    shutil.copyfile(raw.with_suffix(".gro"), dest / (name + "_GMX.gro"))
    print("GROMACS output", dest / itp)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mol2", type=Path)
    p.add_argument("-o", "--out", type=Path, help="New directory, defaults to NAME.silane")
    p.add_argument(
        "--base",
        choices=["gaff", "gaff2"],
        default="gaff2",
        help="Match Antechamber -at (default gaff2)",
    )
    p.add_argument(
        "--lj",
        type=Path,
        default=FRCMOD_DIR / "lj_table1.frcmod",
        help="MASS and NONBON for si and ci",
    )
    p.add_argument(
        "--lcff",
        action="store_true",
        help="Also apply the LC-FF overrides in the final GROMACS files",
    )
    p.add_argument(
        "--topology-test",
        action="store_true",
        help="Allow zero charges and mark the output as test only",
    )
    try:
        build(p.parse_args())
    except (OSError, ValueError, KeyError, IndexError) as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
