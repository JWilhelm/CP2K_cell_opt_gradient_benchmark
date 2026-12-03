"""Energy per force evaluation of CELL_OPT walks: current CP2K master vs the gradient-transform fix.

Reads the json written by analyse_walks.py (A = current master, B = fix). One panel per run,
energy in meV relative to the lowest energy of the two runs (stated in the panel).
Usage: python plot_walks.py <walks.json> <out.pdf> <run> [<run> ...]
"""
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, MultipleLocator

HA_MEV = 27211.386
E_FLOOR = 1e-4  # meV, row for all energies below 1e-3 meV


def nice_step(span, n=5):
    for s in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000):
        if span / s <= n:
            return s
    return 100000


def main(js, out, runs):
    res = json.load(open(js))
    plt.rcParams.update({"font.size": 9, "font.family": "Liberation Sans"})
    fig, axes = plt.subplots(1, len(runs), figsize=(7.0, 2.8))
    for k, (ax, run) in enumerate(zip(axes, runs)):
        ea, eb = res[run]["A"]["E"][:-1], res[run]["B"]["E"][:-1]  # without CP2K's re-evaluation at the end
        e0 = min(ea + eb)
        for e, style, color, name in ((ea, "o-", "0.45", "current CP2K master: %d"), (eb, "s-", "tab:blue", "with the fix: %d")):
            ax.plot(range(1, len(e) + 1), [d if d >= 1e-3 else E_FLOOR for d in ((x - e0) * HA_MEV for x in e)],
                    style, ms=2.5, lw=1.0, color=color,
                    label=name % (len(e) + 1))
        ax.set_yscale("log")
        ax.set_yticks([E_FLOOR] + [10.0**k for k in range(-3, 7)])
        ax.set_yticklabels(["<10$^{-3}$"] + ["10$^{%d}$" % k for k in range(-3, 7)])
        ax.yaxis.set_minor_locator(FixedLocator([m * 10.0**k for k in range(-3, 6) for m in range(2, 10)]))
        ax.axhline(3e-4, color="black", lw=0.6, ls=":")
        ax.set_ylim(5e-5, 1e7)
        ax.set_xlim(0, max(len(ea), len(eb)) + 2)
        ax.set_xlabel("force evaluation")
        if k == 0:
            ax.set_ylabel(r"$E - E_\mathrm{min}$ (meV)")
        ax.xaxis.set_major_locator(MultipleLocator(nice_step(max(len(ea), len(eb)))))
        ax.grid(alpha=0.3)
        ax.text(0.0, 1.03, "(%s) %s" % ("abcdef"[k], run.replace("_", ", ")), transform=ax.transAxes, va="bottom",
                ha="left")
        ax.legend(loc="upper right", frameon=True, fancybox=False, edgecolor="black", facecolor="white",
                  framealpha=1, fontsize=7, title="force evaluations", title_fontsize=7)
    fig.tight_layout()
    fig.savefig(out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
