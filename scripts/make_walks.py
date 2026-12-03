"""CELL_OPT from strongly distorted start cells: current CP2K master vs the gradient-transform fix.

Start cells from the benchmark inputs (stacking axis 4 % compressed, cubic controls 2 %):
the Cartesian stacking axis (cubic: z) is scaled so that it is 0.8, 1.2 or 1.5 times the
equilibrium value, or the stacking vector is sheared by 0.25 of its length. Atoms keep their
scaled coordinates. Optimisers BFGS, LBFGS, CG with the benchmark convergence criteria.
Usage: python make_walks.py <testbed/bfgs dir> <outdir>
"""
import os
import re
import sys

import numpy as np

CRYSTALS = {"hBN": (2, 0.96), "MoS2": (2, 0.96), "GaSe": (2, 0.96), "PbO": (2, 0.96),
            "brucite": (2, 0.96), "NaCl": (2, 0.98), "Si": (2, 0.98)}  # axis, start/equilibrium
STARTS = {"c0.8": 0.8, "c1.2": 1.2, "c1.5": 1.5, "shear": None}
OPTIMIZERS = {"bfgs": "", "lbfgs": "    OPTIMIZER LBFGS\n", "cg": "    OPTIMIZER CG\n"}


def main(src, out):
    for name, (axis, start_ratio) in CRYSTALS.items():
        text = open(os.path.join(src, name + "_compressed", "run.inp")).read()
        cell = np.array([[float(x) for x in re.search(r"^\s*%s\s+(\S+)\s+(\S+)\s+(\S+)\s*$" % lab, text, re.M).groups()]
                         for lab in "ABC"])
        block = re.search(r"&COORD\n(.*?)\s*&END COORD", text, re.S).group(1).split("\n")
        symbols = [l.split()[0] for l in block]
        s_frac = np.array([[float(x) for x in l.split()[1:4]] for l in block]) @ np.linalg.inv(cell)
        for start, ratio in STARTS.items():
            h = cell.copy()
            if ratio is not None:
                h[:, axis] *= ratio / start_ratio
            else:
                s = int(np.argmax(np.abs(cell[:, axis])))
                h[s, 0] += 0.25 * np.linalg.norm(cell[s])
            r = s_frac @ h
            cell_txt = "".join("      %s %14.8f %14.8f %14.8f\n" % (lab, *v) for lab, v in zip("ABC", h)).rstrip("\n")
            coord_txt = "".join("      %-3s %16.10f %16.10f %16.10f\n" % (sy, *p) for sy, p in zip(symbols, r)).rstrip("\n")
            t = re.sub(r"(&CELL\n).*?(\s*&END CELL)", lambda m: m.group(1) + cell_txt + m.group(2), text, flags=re.S)
            t = re.sub(r"(&COORD\n).*?(\s*&END COORD)", lambda m: m.group(1) + coord_txt + m.group(2), t, flags=re.S)
            for opt, line in OPTIMIZERS.items():
                to = t.replace("    MAX_ITER 100\n", "    MAX_ITER 200\n" + line)
                assert "MAX_ITER 200" in to
                d = os.path.join(out, "%s_%s_%s" % (name, start, opt))
                os.makedirs(d, exist_ok=True)
                open(os.path.join(d, "run.inp"), "w").write(to)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
