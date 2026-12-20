"""Apply or audit LC-FF overrides in one ACPYPE topology.

Use -si for the Dong et al. proper torsions in a pretyped si/ci topology.
Use log2gaff.sh -si to build the silicon parameters from a log or MOL2.
See GAFF.md for coverage, examples and test instructions.

LC-FF references 10.1039/C7CP07496D and 10.1039/C5CP03702F.
"""

import argparse
import re
import shutil
from collections import Counter, defaultdict
from datetime import datetime
from math import isclose
from pathlib import Path

# LJ sigma in nm, epsilon in kJ/mol
ATOMTYPE_PARAMS = {
    "o": (0.295992, 0.478608),
    "ca": (0.339967, 0.289824),
    "os": (0.300001, 0.611280),
    "nd": (0.325000, 0.411280),
    "cc": (0.369967, 0.429824),
    "c3": (0.353600, 0.287020),
    "hc": (0.245310, 0.091730),
}
# dihedrals in RB style
DIHEDRAL_PARAMS = {
    ("ca", "ca", "c", "os"): (7.335350, 0.000000, -7.335350, 0.000000, 0.000000, 0.000000),
    ("ca", "ca", "os", "c"): (6.000000, 0.000000, 0.000000, 0.000000, -6.000000, 0.000000),
    ("c3", "c3", "c3", "c3"): (0.565680, 1.697030, 0.000000, -2.262710, 0.000000, 0.000000),
    ("ca", "os", "c3", "c3"): (11.531200, 0.000000, -11.531200, 0.000000, 0.000000, 0.000000),
}

# Accept both orientations of each proper torsion.
for key, coeffs in list(DIHEDRAL_PARAMS.items()):
    rev = key[::-1]
    if rev not in DIHEDRAL_PARAMS:
        DIHEDRAL_PARAMS[rev] = coeffs


def rows(text):
    block = ""
    depth = 0
    for n, line in enumerate(text.splitlines(keepends=True)):
        active = line.partition(";")[0]
        active = active.strip()
        if not active:
            continue
        if active.startswith("["):
            block = active.strip("[] ").lower()
        elif active.startswith("#"):
            if re.match(r"#\s*if", active):
                depth += 1
            elif re.match(r"#\s*endif", active):
                depth -= 1
        else:
            if depth and block in ("atomtypes", "atoms", "dihedrals", "bonds"):
                raise ValueError("Expand conditional topology rows before use.")
            yield n, block, active.split()


def matches(tokens, target):
    return len(tokens) == len(target) and all(
        isclose(float(s), v, rel_tol=1e-7, abs_tol=5e-7) for s, v in zip(tokens, target)
    )


# Dong et al. DOI 10.1039/D1CP01169C, Table S3. Values are Vn/2 in
# kcal/mol for the whole central bond, with IDIVF=9, phase=0, n=3.
SILANE_V = {("ci", "si"): 0.705, ("c3", "ci"): 1.156}


def silane_paths(records, types):
    """Expected explicit 1-4 paths around the two supported central bonds."""
    adj = defaultdict(set)
    for _, section, t in records:
        if section == "bonds":
            i, j = map(int, t[:2])
            adj[i].add(j)
            adj[j].add(i)

    silicon = {i for i, t in types.items() if t == "si"}
    carbon = {i for i, t in types.items() if t == "ci"}
    if not silicon or any(len(adj[s]) != 4 or not adj[s] <= carbon for s in silicon):
        raise ValueError(
            "-si needs a pretyped tetraalkylsilane (si with four ci neighbours). Use log2gaff.sh -si first."
        )
    if carbon != set().union(*(adj[s] for s in silicon)):
        raise ValueError("Unexpected ci outside the Si first shell")
    for i in carbon:
        near = Counter(types[j] for j in adj[i])
        if len(adj[i]) != 4 or near["si"] != 1 or near["hc"] < 2 or near["hc"] + near["c3"] != 3:
            raise ValueError(f"Unsupported alkylsilane environment at ci atom {i}")
    paths = {}
    for i in carbon:
        for j in adj[i]:
            pair = tuple(sorted((types[i], types[j])))
            if pair not in SILANE_V:
                continue
            if len(adj[j]) != 4 or (
                types[j] == "c3" and any(types[k] not in ("hc", "c3") for k in adj[j] - {i})
            ):
                raise ValueError(f"Unsupported alkylsilane environment at {i}-{j}")
            for a in adj[i] - {j}:
                for d in adj[j] - {i}:
                    quartet = (a, i, j, d)
                    if a == d:
                        raise ValueError("Cyclic alkylsilane junction is outside this parameter set")
                    paths[min(quartet, quartet[::-1])] = 4.184 * SILANE_V[pair] / 9
    return paths


def apply(text, atoms=True, dihedrals=True, silane=False):
    """Return the revised topology and a report of differences from the input."""
    lines = text.splitlines(keepends=True)
    records = list(rows(text))
    if sum(b == "moleculetype" for _, b, _ in records) > 1:
        raise ValueError("Use a single molecule per file.")
    types = {int(t[0]): t[1] for _, b, t in records if b == "atoms"}
    if dihedrals and not types:
        raise ValueError("No explicit [ atoms ] found. Supply the molecular .itp or an inline .top.")
    if atoms and not any(b == "atomtypes" for _, b, _ in records):
        raise ValueError("No inline [ atomtypes ] found.")
    diffs, counts = [], Counter()
    if silane and not dihedrals:
        raise ValueError("-si requires dihedral processing. Remove -a or use -d -si.")
    si_paths = silane_paths(records, types) if silane else {}
    handled = set()
    for n, block, t in records:
        if atoms and block == "atomtypes" and t[0] in ATOMTYPE_PARAMS:
            if len(t) < 6 or t[-3] != "A":
                raise ValueError(f"Unexpected [ atomtypes ] line {n + 1}")
            lj = ATOMTYPE_PARAMS[t[0]]
            counts["types"] += 1
            if not matches(t[-2:], lj):
                diffs.append(
                    f"{t[0]} active sigma/epsilon {' '.join(t[-2:])} -> {lj[0]:.6f} {lj[1]:.6f}"
                )
                # Edit the last two *active* columns, even with an ACPYPE comment.
                code, sep, comment = lines[n].rstrip("\r\n").partition(";")
                sigma, eps = list(re.finditer(r"\S+", code))[-2:]
                code = (
                    code[: sigma.start()]
                    + f"{lj[0]:.6f}"
                    + code[sigma.end() : eps.start()]
                    + f"{lj[1]:.6f}"
                    + code[eps.end() :]
                )
                lines[n] = code + sep + comment + "\n"
        if not dihedrals or block != "dihedrals" or len(t) < 5 or t[4] not in ("1", "3", "9"):
            continue  # keep function 2/4 impropers and unrelated rows
        ids = tuple(map(int, t[:4]))
        key = min(ids, ids[::-1])
        sequence = tuple(types[i] for i in ids)
        coeff = DIHEDRAL_PARAMS.get(sequence)
        if coeff is None and key not in si_paths:
            continue
        if (t[4] == "3" and len(t) != 11) or (t[4] != "3" and len(t) != 8):
            raise ValueError(f"Expected one explicit, single-state proper on line {n + 1}")
        if key in handled:
            lines[n] = ""
            counts["extra terms"] += 1
            diffs.append(f"{ids} extra term removed from replaced proper")
            continue
        handled.add(key)
        if key in si_paths:
            counts["silane paths"] += 1
            k = si_paths[key]
            # ACPYPE prints k to five decimal places.
            if (
                t[4] == "9"
                and float(t[5]) == 0
                and isclose(float(t[6]), k, abs_tol=5.01e-6)
                and float(t[7]) == 3
            ):
                continue
            fields = ["9", "0.0", f"{k:.9f}", "3"]
            label = "Dong S3"
        else:
            counts["propers"] += 1
            if t[4] == "3" and matches(t[5:], coeff):
                continue
            fields = ["3"] + [f"{v:.6f}" for v in coeff]
            label = "LC-FF RB"
        diffs.append(f"{ids} {'-'.join(sequence)} -> {label}")
        _, sep, comment = lines[n].rstrip("\r\n").partition(";")
        lines[n] = "    ".join(t[:4] + fields) + ("   " + sep + comment if sep else "") + "\n"
    missing = set(si_paths) - handled
    if missing:
        raise ValueError(
            f"Missing {len(missing)} proper paths, including {min(missing)}. Rebuild with log2gaff.sh -si."
        )
    return "".join(lines), diffs, dict(counts)


def update_atomtypes(lines):
    return apply("".join(lines), dihedrals=False)[0].splitlines(keepends=True)


def update_dihedrals(lines, quiet=False, silane=False):
    text, diffs, _ = apply("".join(lines), atoms=False, silane=silane)
    if not quiet:
        for diff in diffs:
            print(diff)
    return text.splitlines(keepends=True)


def parse_atomtypes(lines):
    return {int(t[0]): t[1] for _, section, t in rows("".join(lines)) if section == "atoms"}


# insert comment under ACPYPE header


def insert_header_comment(lines):
    for idx, L in enumerate(lines):
        if L.startswith(";") and "created by acpype" in L.lower():
            comment = f"; Updated by gaff_lcff.py on {datetime.now().isoformat()}\n"
            lines.insert(idx + 1, comment)
            break
    return lines


def main():
    parser = argparse.ArgumentParser(description="Patch or audit one GAFF-LCFF GROMACS topology")
    parser.add_argument("infile", type=Path, help="Single molecular ACPYPE topology")
    parser.add_argument(
        "outfile", type=Path, nargs="?", help="New file (default: update input with backup)"
    )
    parser.add_argument(
        "--audit", action="store_true", help="Read only. Exit 1 if matching terms differ."
    )
    parser.add_argument(
        "--backoff", action="store_true", help="Disable the .bak copy for an in-place change"
    )
    parser.add_argument("-q", "--quiet", action="store_true")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("-a", "--atoms", action="store_true", help="Only patch atom-type LJ values")
    group.add_argument("-d", "--dihedrals", action="store_true", help="Only patch proper torsions")
    parser.add_argument(
        "-si",
        "--silane",
        action="store_true",
        help="Include Dong alkylsilane torsions on a pretyped si/ci topology",
    )
    a = parser.parse_args()
    if a.audit and a.outfile:
        parser.error("--audit only accepts an input file")
    try:
        original = a.infile.read_text()
        result, diffs, counts = apply(
            original, atoms=not a.dihedrals, dihedrals=not a.atoms, silane=a.silane
        )
        if not a.quiet:
            for diff in diffs:
                print(diff)
        print("Matched", counts, "| differences", len(diffs))
        if a.audit:
            if not counts:
                parser.error("No matching terms found in the requested sections.")
            return int(bool(diffs))
        if original != result and "Updated by gaff_lcff.py" not in original:
            result = "".join(insert_header_comment(result.splitlines(keepends=True)))
        out = a.outfile or a.infile
        if out.resolve() == a.infile.resolve():
            if original == result:
                return 0
            if not a.backoff:
                backup = Path(str(out) + ".bak")
                index = 1
                while backup.exists():
                    backup = Path(f"{out}.bak.{index}")
                    index += 1
                if not a.quiet:
                    print("Backup", backup)
                shutil.copy2(out, backup)
            out.write_text(result)
        else:
            with out.open("x") as fp:
                fp.write(result)
        return 0
    except (OSError, ValueError, KeyError, IndexError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    raise SystemExit(main())
