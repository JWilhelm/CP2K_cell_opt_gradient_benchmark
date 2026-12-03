"""CELL_OPT gradient test: atom gradient in the optimiser's variables x = h_ref h^-1 r.

For every crystal the start cell h_ref of the benchmark (stacking axis compressed by 4 %) is
deformed to h: stacking axis stretched by lambda = 1.0, 1.1, 1.3, 1.5, 2.0, or the stacking
vector sheared by 0.25 of its length. Atoms keep their scaled coordinates and get one fixed
random displacement (0.1 A) so that every force component is non-zero. Per cell: one
ENERGY_FORCE run (c0) and six energies with atom IATOM moved by +-DELTA along the optimiser
coordinates x_k, i.e. r -> r +- DELTA * h h_ref^-1 e_k.
Usage: python make_gradient_test.py <benchmark calculations/cell_opt dir> <outdir>
"""
import json
import os
import re
import sys

import numpy as np

BOHR = 0.529177210903
DELTA = 0.01  # bohr, step in the optimiser's coordinate
IATOM = 1  # zero-based atom that is displaced
CRYSTALS = {"hBN": 2, "MoS2": 2, "WSe2": 2, "GaSe": 2, "PbO": 2, "brucite": 2,
            "blackP": 1, "NaCl": 2, "Si": 2, "KTaO3": 2}  # Cartesian stacking axis (cubic: z)
CASES = {"l1.0": 1.0, "l1.1": 1.1, "l1.3": 1.3, "l1.5": 1.5, "l2.0": 2.0, "shear": None}


def deformed_cell(h_ref, axis, case):
    h = h_ref.copy()
    if CASES[case] is not None:
        h[:, axis] *= CASES[case]
    else:
        s = int(np.argmax(np.abs(h_ref[:, axis])))  # lattice vector along the stacking axis
        perp = (axis + 1) % 3 if axis != 2 else 0
        h[s, perp] += 0.25 * np.linalg.norm(h_ref[s])
    return h


def write_input(text, cell, symbols, pos, path):
    cell_txt = "".join("      %s %14.8f %14.8f %14.8f\n" % (lab, *v) for lab, v in zip("ABC", cell))
    coord_txt = "".join("      %-3s %16.10f %16.10f %16.10f\n" % (s, *p) for s, p in zip(symbols, pos))
    text = re.sub(r"(&CELL\n).*?(\s*&END CELL)", lambda m: m.group(1) + cell_txt.rstrip("\n") + m.group(2), text, flags=re.S)
    text = re.sub(r"(&COORD\n).*?(\s*&END COORD)", lambda m: m.group(1) + coord_txt.rstrip("\n") + m.group(2), text, flags=re.S)
    os.makedirs(path, exist_ok=True)
    with open(os.path.join(path, "run.inp"), "w") as f:
        f.write(text)


def main(src, out):
    rng = np.random.RandomState(6748)
    meta = {}
    for name, axis in CRYSTALS.items():
        text = open(os.path.join(src, name + "_compressed", "run.inp")).read()
        text = re.sub(r"&MOTION.*?&END MOTION\n", "", text, flags=re.S)
        text = text.replace("RUN_TYPE CELL_OPT", "RUN_TYPE ENERGY_FORCE")
        text = text.replace("STRESS_TENSOR ANALYTICAL", "STRESS_TENSOR NONE")
        text = re.sub(r"EPS_SCF\s+\S+", "EPS_SCF 1.0E-9", text)
        text = text.replace("  &PRINT\n    &STRESS_TENSOR ON\n    &END STRESS_TENSOR\n  &END PRINT\n",
                            "  &PRINT\n    &FORCES ON\n    &END FORCES\n  &END PRINT\n")
        assert "&FORCES ON" in text and "ENERGY_FORCE" in text
        cell = np.array([[float(x) for x in re.search(r"^\s*%s\s+(\S+)\s+(\S+)\s+(\S+)\s*$" % lab, text, re.M).groups()]
                         for lab in "ABC"])
        block = re.search(r"&COORD\n(.*?)\s*&END COORD", text, re.S).group(1).split("\n")
        symbols = [l.split()[0] for l in block]
        r_ref = np.array([[float(x) for x in l.split()[1:4]] for l in block])
        s_frac = r_ref @ np.linalg.inv(cell)  # rows: r = s h
        disp = rng.normal(size=r_ref.shape)
        disp *= 0.1 / np.linalg.norm(disp, axis=1)[:, None]
        for case in CASES:
            h = deformed_cell(cell, axis, case)
            r = s_frac @ h + disp
            m = np.linalg.inv(cell) @ h  # row convention: r = x h_ref^-1 h, so dr/dx_k = row k of m
            d = os.path.join(out, "%s_%s" % (name, case))
            write_input(text, h, symbols, r, os.path.join(d, "c0"))
            for k, lab in enumerate("xyz"):
                for sgn, tag in ((1, "p"), (-1, "m")):
                    rp = r.copy()
                    rp[IATOM] += sgn * DELTA * BOHR * m[k]
                    write_input(text, h, symbols, rp, os.path.join(d, lab + tag))
            meta["%s_%s" % (name, case)] = {"h_ref": cell.tolist(), "h": h.tolist(), "iatom": IATOM,
                                            "delta_bohr": DELTA}
    json.dump(meta, open(os.path.join(out, "meta.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
