"""Read-only comparison of Case I structures with the February workbook.

The source numbering, geometry matches and energy rows are diagnostics.
We never change the conformer weights used to reproduce the reported rate.
"""
import argparse
from itertools import combinations, permutations, product
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np

from tools.audit_case_i import DEFAULT, column, sheet

# Atom order after assigning connectivity. All 24 permutations of the
# equivalent H labels are considered for each pair of minima.
# C1 C2 C3 C4 Me OH Oprox Oterm  H(C1)x2 H(C3) H(C4)x2 H(Me)x3 H(OH).
H_COUNTS = (2, 0, 1, 2, 3, 1, 0, 0)
PERM = np.array([[*range(8), *c1, 10, *c4, *me, 16]
                 for c1, c4, me in product(permutations((8, 9)), permutations((11, 12)),
                                           permutations((13, 14, 15)))])
LIMIT = .001  # all-atom RMSD in angstrom


def structures(folder):
    with ZipFile(folder/"cartesian coordinates.docx") as doc:
        word = ET.fromstring(doc.read("word/document.xml"))
    lines = ["".join(p.itertext()).strip() for p in word.iterfind(".//{*}p")]
    blocks = []
    for line in lines:
        if line.startswith("Cartesian Coordinates for the different"):
            blocks.append([])
        elif line.isdigit():
            if int(line) != len(blocks[-1])+1:
                raise ValueError("Check geometry numbering")
            blocks[-1].append([])
        elif line and line.split()[0] in {"C", "O", "H"}:
            atom, *coords = line.split()
            blocks[-1][-1].append((atom, *map(float, coords)))
    if [len(section) for section in blocks] != [57, 28, 7]:
        raise ValueError("Check Case I coordinate sections")
    return blocks


def ordered(atoms, expected):
    """Check the OH position and distinguish beta from terminal Z addition."""
    elem = np.array([a[0] for a in atoms])
    xyz = np.array([a[1:] for a in atoms])
    if xyz.shape != (17, 3) or sorted(elem) != sorted("C"*5+"H"*9+"O"*3):
        raise ValueError("Expected C5H9O3")
    dist = np.linalg.norm(xyz[:, None]-xyz[None, :], axis=2)

    def near(i, atom):
        return np.flatnonzero((elem == atom) & (dist[i] > 0) & (dist[i] < 1.75))

    oh, = [i for i in np.flatnonzero(elem == "O") if len(near(i, "O")) == 0]
    c1, = near(oh, "C")
    c2, = near(c1, "C")
    if len(near(c2, "C")) != 3:
        raise ValueError("The hydroxymethyl carbon must be adjacent to the methyl-substituted carbon")
    c3, = [i for i in near(c2, "C") if len(near(i, "C")) == 2]
    c4, = [i for i in near(c3, "C") if i != c2]
    me, = [i for i in near(c2, "C") if i not in (c1, c3)]
    prox, = [i for i in np.flatnonzero(elem == "O") if i != oh and len(near(i, "C"))]
    term, = near(prox, "O")
    attached, = near(prox, "C")
    if expected == "beta":
        if attached != c2:
            raise ValueError("Expected a beta peroxy radical")
    else:
        axis = xyz[c3]-xyz[c2]
        same_side = np.cross(xyz[c1]-xyz[c2], axis) @ np.cross(xyz[c4]-xyz[c3], axis)
        if attached != c4 or same_side <= 0.:
            raise ValueError("Expected Z-delta connectivity")
    heavy = [c1, c2, c3, c4, me, oh, prox, term]
    groups = [[] for _ in heavy]
    for h in np.flatnonzero(elem == "H"):
        groups[np.argmin(dist[h, heavy])].append(h)
    if expected == "TS":
        # The transferring H may be closest to either end of the reaction coordinate.
        moving, = [h for h in np.flatnonzero(elem == "H") if max(dist[h, c1], dist[h, term]) < 1.4]
        if moving in groups[-1]:
            groups[-1].remove(moving)
            groups[0].append(moving)
    if tuple(map(len, groups)) != H_COUNTS:
        raise ValueError("Check hydrogen assignments")
    return xyz[heavy + [h for group in groups for h in group]]


def rmsd(x, y):
    """Minimum Kabsch RMSD for proper rotations and for reflected structures separately."""
    a, b = x-x.mean(axis=0), (y-y.mean(axis=0))[PERM]
    u, _, vt = np.linalg.svd(a.T @ b)
    handed = np.sign(np.linalg.det(u @ vt))

    def best(sign):
        left = u.copy()
        left[:, :, -1] *= (sign * handed)[:, None]
        residual = a @ (left @ vt) - b
        return float(np.sqrt(np.sum(residual**2, axis=(1, 2)).min()/len(x)))

    return best(1), best(-1)


def matches(x):
    ids = list(range(1, len(x)+1))
    pairs, mirrors = {}, {}
    for i, j in combinations(ids, 2):
        proper, mirror = rmsd(x[i-1], x[j-1])
        if proper < LIMIT:
            pairs[i, j] = proper
        if mirror < LIMIT:
            mirrors[i, j] = mirror
    groups = []
    for i in ids:
        if any(i in group for group in groups):
            continue
        group = [i] + [j for j in ids if (i, j) in pairs]
        groups.append(group)
    if ({key for group in groups for key in combinations(group, 2)} != set(pairs)
            or sum(map(len, groups)) != len(ids)):
        raise ValueError("Non-transitive match. Check pair distances before grouping")
    return groups, pairs, mirrors


def log_numbers(archive, records):
    """Map the coordinate document to the final standard orientations in the logs."""
    mapping = {}
    atom = {1: "H", 6: "C", 8: "O"}
    with ZipFile(archive) as z:
        for name in z.namelist():
            if name.endswith(".log"):
                text = z.read(name).decode(errors="replace").rsplit("Standard orientation:", 1)[-1]
                block = [row.split() for row in text.splitlines()[5:22]]
                xyz = [(atom[int(row[1])], *map(float, row[-3:])) for row in block]
                mapping[records.index(xyz)+1] = int(Path(name).name.split(".")[0])
    if len(mapping) != len(records):
        raise ValueError(f"Incomplete correspondence to {archive.name}")
    return mapping


def audit(folder):
    base = folder/"Some_files"
    beta, z, ts = structures(base)
    beta_ids = log_numbers(base/"APRIME.zip", beta)
    ts_ids = log_numbers(base/"path1TS.zip", ts)
    if sorted(ts_ids.items()) != [(i, i) for i in range(1, 8)]:
        raise ValueError("Recheck transition-state file order")
    counts = []
    for label, records in [("beta", beta), ("Z", z), ("TS", ts)]:
        groups, pairs, mirrors = matches([ordered(atoms, label) for atoms in records])
        counts.append(len(groups))
        print(f"{label} has {len(records)} entries in {len(groups)} groups at {LIMIT} angstrom RMSD.")
        if pairs:
            print("  Rotation matches", [g for g in groups if len(g) > 1])
            print(f"  Largest within-group RMSD = {max(pairs.values()):.7f} angstrom")
        if mirrors:
            print("  Additional mirror pairs, kept separate", sorted(mirrors))
    with ZipFile(base/"rate_w_jnh_comments_7feb.xlsx") as book:
        energies, s3, s4 = (sheet(book, i) for i in (2, 3, 4))
    by_id = dict(zip(column(energies, "B", 1, 57), column(energies, "G", 1, 57)))
    duplicates = [beta_ids[9], beta_ids[54]]
    if (duplicates != [9, 58] or "I17" in s4 or
            not (by_id[9] == by_id[58] == float(s3["A16"]) == float(s3["A17"]))):
        raise ValueError("Recheck the repeated beta entry")
    print(f"Beta entries 9 and 54 match logs 9 and 58, both {by_id[9]:.6f} hartree.")
    print("Sheet4 omits one instance at I17. No Z degeneracy or energy assignment is inferred.")
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=DEFAULT)
    audit(parser.parse_args().folder)
