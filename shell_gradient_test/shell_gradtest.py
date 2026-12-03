"""CELL_OPT gradient test for a core-shell crystal (ZrO2 of Fist/regtest-opt/cell_sym_none).

Optimiser variables of cores and shells: x = h_ref h^-1 r (apply_cell_change). The start cell h_ref is
deformed to h (axis c x1.0, x1.3, x2.0, c sheared by 0.25 |c|); cores get a fixed random displacement of
0.1 A, shells sit 0.05 A off their core. Gradient of one core and one shell (Zr atom 2, O atom 5):
  finite difference of E along x_k (delta 0.01 bohr),
  current master: core h_ref h^-1 (-F), shell -F (loop to natom leaves shells untransformed),
  fix:            core and shell h_ref^-T h^T (-F).
Usage: python shell_gradtest.py make <base.inp> <outdir> | analyse <outdir> <cp2k.psmp>
"""
import json, os, re, subprocess, sys
import numpy as np

BOHR = 0.529177210903
DELTA = 0.01
CASES = {"l1.0": 1.0, "l1.3": 1.3, "l2.0": 2.0, "shear": None}
PARTICLES = [("core", 1), ("shell", 1), ("core", 4), ("shell", 4)]


def deformed(h_ref, case):
    h = h_ref.copy()
    if CASES[case] is None:
        h[2, 1] += 0.25 * np.linalg.norm(h_ref[2])
    else:
        h[2] *= CASES[case]
    return h


def write(text, h, sym, core, shell, path):
    cell = "".join("      %s %14.8f %14.8f %14.8f\n" % (l, *v) for l, v in zip("ABC", h))
    t = re.sub(r"(&CELL\n).*?(\n\s*SYMMETRY)", lambda m: m.group(1) + cell.rstrip("\n") + m.group(2), text, flags=re.S)
    co = "".join("      %-3s %18.12f %18.12f %18.12f\n" % (s, *p) for s, p in zip(sym, core))
    cc = "".join("      %-3s %18.12f %18.12f %18.12f %d\n" % (s, *p, i + 1) for i, (s, p) in enumerate(zip(sym, core)))
    sc = "".join("      %-3s %18.12f %18.12f %18.12f %d\n" % (s, *p, i + 1) for i, (s, p) in enumerate(zip(sym, shell)))
    t = re.sub(r"&COORD\n.*?&END COORD", "&COORD\n" + co + "    &END COORD\n    &CORE_COORD\n" + cc +
               "    &END CORE_COORD\n    &SHELL_COORD\n" + sc + "    &END SHELL_COORD", t, flags=re.S)
    os.makedirs(path, exist_ok=True)
    open(os.path.join(path, "run.inp"), "w").write(t)


def make(base, out):
    text = open(base).read()
    h_ref = np.array([[float(x) for x in re.search(r"^\s*%s\s+(\S+)\s+(\S+)\s+(\S+)\s*$" % l, text, re.M).groups()] for l in "ABC"])
    block = re.search(r"&COORD\n\s*SCALED\n(.*?)\n\s*&END COORD", text, re.S).group(1).split("\n")
    sym = [l.split()[0] for l in block]
    s = np.array([[float(x) for x in l.split()[1:4]] for l in block])
    rng = np.random.RandomState(6013)
    d1 = rng.normal(size=s.shape); d1 *= 0.1 / np.linalg.norm(d1, axis=1)[:, None]
    d2 = rng.normal(size=s.shape); d2 *= 0.05 / np.linalg.norm(d2, axis=1)[:, None]
    meta = {"h_ref": h_ref.tolist(), "delta": DELTA, "particles": PARTICLES, "cases": {}}
    for case in CASES:
        h = deformed(h_ref, case)
        core = s @ h + d1
        shell = core + d2
        m = np.linalg.inv(h_ref) @ h  # rows: dr/dx_k
        write(text, h, sym, core, shell, os.path.join(out, case, "c0"))
        for kind, i in PARTICLES:
            for k, lab in enumerate("xyz"):
                for sg, tag in ((1, "p"), (-1, "m")):
                    c, sh = core.copy(), shell.copy()
                    (c if kind == "core" else sh)[i] += sg * DELTA * BOHR * m[k]
                    write(text, h, sym, c, sh, os.path.join(out, case, "%s%d_%s%s" % (kind, i + 1, lab, tag)))
        meta["cases"][case] = h.tolist()
    json.dump(meta, open(os.path.join(out, "meta.json"), "w"), indent=1)


def run(d, exe):
    if not os.path.exists(os.path.join(d, "run.out")):
        subprocess.run([exe, "-i", "run.inp", "-o", "run.out"], cwd=d, check=True)
    t = open(os.path.join(d, "run.out")).read()
    return t


def energy(t):
    return float(re.findall(r"ENERGY\| Total FORCE_EVAL \( FIST \) energy \[hartree\]\s+(\S+)", t)[-1])


def forces(t, label):
    block = t.split("FORCES| %s particle forces [hartree/bohr]" % label)[1].split("\n\n")[0]
    rows = re.findall(r"^ FORCES\|\s+\d+\s+(\S+)\s+(\S+)\s+(\S+)\s+\S+\s*$", block, re.M)
    return np.array([[float(v) for v in r] for r in rows])


def analyse(out, exe):
    meta = json.load(open(os.path.join(out, "meta.json")))
    h_ref = np.array(meta["h_ref"]).T
    lines = ["case   particle   component   FD   current-master   transpose-natom   fix   [1e-3 Ha/bohr]"]
    count = {}
    for case, hrows in meta["cases"].items():
        h = np.array(hrows).T
        t0 = run(os.path.join(out, case, "c0"), exe)
        for kind, i in meta["particles"]:
            f = forces(t0, "Core" if kind == "core" else "Shell")[i]
            fd = np.array([(energy(run(os.path.join(out, case, "%s%d_%sp" % (kind, i + 1, l)), exe)) -
                            energy(run(os.path.join(out, case, "%s%d_%sm" % (kind, i + 1, l)), exe))) / (2 * meta["delta"])
                           for l in "xyz"])
            fix = np.linalg.solve(h_ref.T, h.T @ -f)
            old = h_ref @ np.linalg.solve(h, -f)
            master = old if kind == "core" else -f
            tn = fix if kind == "core" else -f
            tol = 0.01 * np.max(np.abs(fd)) + 2e-6
            for name, g in (("master", master), ("transpose_natom", tn), ("fix", fix)):
                key = (kind, name)
                count.setdefault(key, [0, 0])
                count[key][0] += bool(np.any(np.abs(g - fd) > tol)); count[key][1] += 1
            for k, l in enumerate("xyz"):
                lines.append("%-6s %s%-3d %s  %10.4f %10.4f %10.4f %10.4f" % (case, kind, i + 1, l, 1e3 * fd[k], 1e3 * master[k], 1e3 * tn[k], 1e3 * fix[k]))
    lines.append("")
    for (kind, name), (w, n) in sorted(count.items()):
        lines.append("%s gradients wrong with %s: %d of %d" % (kind, name, w, n))
    open(os.path.join(out, "shell_gradient_test.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    make(sys.argv[2], sys.argv[3]) if sys.argv[1] == "make" else analyse(sys.argv[2], sys.argv[3])
