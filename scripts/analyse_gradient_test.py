"""Compare the atom gradient handed to the CELL_OPT optimiser with a finite difference.

Optimiser variable of an atom: x = h_ref h^-1 r (CP2K column convention, r = h s, x = h_ref s).
  finite difference: g_k = (E(x + delta e_k) - E(x - delta e_k)) / (2 delta)
  current master (apply_cell_change): g = h_ref h^-1 (-F)       (forces mapped like positions)
  fix:                                g = h_ref^-T h^T (-F)     (transpose Jacobian of r(x))
A case is correct when every component agrees with the finite difference within
1 % of the largest finite-difference component plus 2e-6 Ha/bohr.
Usage: python analyse_gradient_test.py <gradtest dir>  -> gradient_test.txt
"""
import json
import os
import re
import sys

import numpy as np


def energy(path):
    txt = open(os.path.join(path, "run.out")).read()
    if "SCF run converged" not in txt:
        raise RuntimeError("SCF not converged in " + path)
    return float(re.findall(r"ENERGY\| Total FORCE_EVAL \( QS \) energy \[(?:a\.u\.|hartree)\]:?\s+(\S+)", txt)[-1])


def forces(path):
    txt = open(os.path.join(path, "run.out")).read()
    block = txt.split("FORCES| Atomic forces [hartree/bohr]")[-1]
    rows = re.findall(r"^ FORCES\|\s+\d+\s+(\S+)\s+(\S+)\s+(\S+)\s+\S+\s*$", block, re.M)
    return np.array([[float(v) for v in r] for r in rows])


def main(top):
    meta = json.load(open(os.path.join(top, "meta.json")))
    lines = ["case  lambda  wrong_master  wrong_fix  max|FD|  max|master-FD|  max|fix-FD|  [Ha/bohr]"]
    examples = []
    n_wrong_master = n_wrong_fix = 0
    for case, m in sorted(meta.items()):
        d = os.path.join(top, case)
        h_ref = np.array(m["h_ref"]).T  # columns = cell vectors (CP2K hmat), in angstrom
        h = np.array(m["h"]).T
        delta = m["delta_bohr"]
        f = forces(os.path.join(d, "c0"))[m["iatom"]]
        fd = np.array([(energy(os.path.join(d, k + "p")) - energy(os.path.join(d, k + "m"))) / (2 * delta)
                       for k in "xyz"])
        g_master = h_ref @ np.linalg.solve(h, -f)
        g_fix = np.linalg.solve(h_ref.T, h.T @ -f)
        tol = 0.01 * np.max(np.abs(fd)) + 2e-6
        wm = bool(np.any(np.abs(g_master - fd) > tol))
        wf = bool(np.any(np.abs(g_fix - fd) > tol))
        n_wrong_master += wm
        n_wrong_fix += wf
        lam = case.split("_")[-1]
        lines.append("%-14s %6s  %5s  %5s  %.3e  %.3e  %.3e" % (case, lam, wm, wf, np.max(np.abs(fd)),
                                                                np.max(np.abs(g_master - fd)), np.max(np.abs(g_fix - fd))))
        examples.append((case, fd, g_master, g_fix))
    lines.append("wrong: current master %d of %d, fix %d of %d" % (n_wrong_master, len(meta), n_wrong_fix, len(meta)))
    lines.append("")
    lines.append("gradient of atom %d in the optimiser variables [1e-3 Ha/bohr]: x y z" % (meta[case]["iatom"] + 1))
    for case, fd, gm, gf in examples:
        lines.append("%-14s FD %9.4f %9.4f %9.4f | master %9.4f %9.4f %9.4f | fix %9.4f %9.4f %9.4f"
                     % ((case,) + tuple(1e3 * fd) + tuple(1e3 * gm) + tuple(1e3 * gf)))
    out = "\n".join(lines) + "\n"
    open(os.path.join(top, "..", "gradient_test.txt"), "w").write(out)
    print(out)


if __name__ == "__main__":
    main(sys.argv[1])
