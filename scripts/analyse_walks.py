"""CELL_OPT runs of two binaries on the same inputs: evaluations, energy rises, final cell.

Usage: python analyse_walks.py <dir A> <dir B> <out.txt>   (each holds <run>/run.out)
An energy rise is E_k > E_(k-1) + 1e-6 Ha (0.03 meV) between consecutive force evaluations.
Writes a per-run table, the totals and walks_<A|B>.json with E per evaluation.
"""
import glob
import json
import os
import re
import sys

HA_MEV = 27211.386


def summarise(path):
    text = open(path).read()
    e = [float(x) for x in re.findall(r"ENERGY\| Total FORCE_EVAL \( \S+ \) energy \[(?:a\.u\.|hartree)\]:?\s+(\S+)", text)]
    abc = [float(x) for x in re.findall(r"CELL\| Vector [abc] .*\|[abc]\| =\s+(\S+)", text)[-3:]]
    return {"E": e, "n_eval": len(e), "converged": "GEOMETRY OPTIMIZATION COMPLETED" in text,
            "finished": "PROGRAM ENDED AT" in text, "abc": abc,
            "rises": sum(1 for a, b in zip(e, e[1:]) if b > a + 1e-6),
            "max_rise_meV": max([0.0] + [(b - a) * HA_MEV for a, b in zip(e, e[1:])])}


def main(dir_a, dir_b, out):
    runs = sorted(os.path.basename(os.path.dirname(p)) for p in glob.glob(os.path.join(dir_a, "*", "run.out")))
    res = {}
    lines = ["%-22s | %5s %5s %6s %8s | %5s %5s %6s %8s | %9s %8s" % (
        "run", "evalA", "conv", "rises", "maxrise", "evalB", "conv", "rises", "maxrise", "dE_end", "max_dabc")]
    lines.append("%-22s | %38s | %38s | %9s %8s" % ("", "A = " + dir_a, "B = " + dir_b, "B-A [meV]", "[mA]"))
    tot = {"A": [0, 0, 0, 0], "B": [0, 0, 0, 0]}
    for run in runs:
        pa, pb = os.path.join(dir_a, run, "run.out"), os.path.join(dir_b, run, "run.out")
        if not os.path.exists(pb):
            continue
        a, b = summarise(pa), summarise(pb)
        res[run] = {"A": a, "B": b}
        de = (b["E"][-1] - a["E"][-1]) * HA_MEV if a["E"] and b["E"] else float("nan")
        dabc = 1e3 * max(abs(x - y) for x, y in zip(a["abc"], b["abc"])) if a["abc"] and b["abc"] else float("nan")
        lines.append("%-22s | %5d %5d %6d %8.2f | %5d %5d %6d %8.2f | %9.3f %8.2f" % (
            run, a["n_eval"], a["converged"], a["rises"], a["max_rise_meV"],
            b["n_eval"], b["converged"], b["rises"], b["max_rise_meV"], de, dabc))
        for k, r in (("A", a), ("B", b)):
            tot[k][0] += r["n_eval"]
            tot[k][1] += r["converged"]
            tot[k][2] += r["rises"]
            tot[k][3] += r["rises"] > 0
    n = len(res)
    for k, d in (("A", dir_a), ("B", dir_b)):
        lines.append("%s %s: %d runs, %d evaluations, %d converged, %d energy rises in %d runs"
                     % (k, d, n, tot[k][0], tot[k][1], tot[k][2], tot[k][3]))
    open(out, "w").write("\n".join(lines) + "\n")
    json.dump(res, open(os.path.splitext(out)[0] + ".json", "w"))
    print("\n".join(lines))


if __name__ == "__main__":
    main(*sys.argv[1:4])
