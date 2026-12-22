"""Error tables, grid convergence and plots from the files in results/."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline

RES, NS = (100, 400, 1000), (32, 64, 128, 256)
SUSPECT = (400, "v", 0.9063)          # published value that does not fit its neighbours


def table(path):
    with open(path) as fh:
        rows = list(csv.reader(fh))[1:]
    return np.array(rows, dtype=float)


def profile(re, n, comp):
    a = table(f"results/Re{re}_N{n}_{comp}.csv")
    return CubicSpline(a[:, 0], a[:, 1])


def errors(diff):
    return np.sqrt(np.mean(diff ** 2)), np.max(np.abs(diff))


lines = ["## Against Ghia et al. (1982)", "",
         "| Re | N | u rms | u max | v rms | v max |", "|---|---|---|---|---|---|"]
for re in RES:
    for n in NS:
        row = [str(re), str(n)]
        for comp in "uv":
            a = table(f"results/Re{re}_N{n}_ghia_{comp}.csv")
            keep = ~((re == SUSPECT[0]) & (comp == SUSPECT[1]) & np.isclose(a[:, 0], SUSPECT[2]))
            row += [f"{e:.4f}" for e in errors(a[keep, 2] - a[keep, 1])]
        lines.append("| " + " | ".join(row) + " |")

lines += ["", "## Re = 1000 against Erturk et al. (2005)", "",
          "| N | u max | v max |", "|---|---|---|"]
for n in NS:
    e = []
    for comp in "uv":
        a = table(f"benchmarks/erturk_re1000_{comp}.csv")
        e.append(errors(profile(1000, n, comp)(a[:, 0]) - a[:, 1])[1])
    lines.append(f"| {n} | {e[0]:.4f} | {e[1]:.4f} |")

lines += ["", "## Grid convergence of this solver", "",
          "Largest change in u on the vertical centreline when the grid is halved.", "",
          "| Re | 32 to 64 | 64 to 128 | 128 to 256 | observed order |", "|---|---|---|---|---|"]
s = np.linspace(0, 1, 201)
for re in RES:
    d = [np.max(np.abs(profile(re, 2 * n, "u")(s) - profile(re, n, "u")(s))) for n in NS[:-1]]
    lines.append(f"| {re} | {d[0]:.5f} | {d[1]:.5f} | {d[2]:.5f} | {np.log2(d[1] / d[2]):.2f} |")
open("results/validation.md", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

fig, ax = plt.subplots(1, 2, figsize=(10, 4.3))
for re, style in zip(RES, ("k-", "r-", "k--")):
    for k, comp in enumerate("uv"):
        a = table(f"results/Re{re}_N256_{comp}.csv")
        g = table(f"results/Re{re}_N256_ghia_{comp}.csv")
        x, y = (a[:, 1], a[:, 0]) if comp == "u" else (a[:, 0], a[:, 1])
        px, py = (g[:, 1], g[:, 0]) if comp == "u" else (g[:, 0], g[:, 1])
        ax[k].plot(x, y, style, lw=1.3, label=f"Re {re}")
        ax[k].plot(px, py, "o", ms=3.5, mfc="none", color=style[0])
        if re == 400 and comp == "v":
            i = np.argmin(np.abs(g[:, 0] - SUSPECT[2]))
            ax[k].annotate("published point\noff the curve", (g[i, 0], g[i, 1]), (0.45, -0.45),
                           arrowprops={"arrowstyle": "->"}, fontsize=8)
ax[0].set(xlabel="u at x = 0.5", ylabel="y")
ax[1].set(xlabel="x", ylabel="v at y = 0.5")
ax[0].legend(title="lines: this solver\ncircles: Ghia et al.")
fig.tight_layout()
fig.savefig("results/profiles.png", dpi=170)

fig, ax = plt.subplots(1, 3, figsize=(11, 3.8))
for a, re in zip(ax, RES):
    psi = np.loadtxt(f"results/Re{re}_N256_psi.csv", delimiter=",")
    g = np.linspace(0, 1, psi.shape[0])
    lo = psi.min()
    levels = np.concatenate([lo * np.linspace(0.98, 0.02, 14), [-1e-5, 1e-6, 1e-5, 1e-4, 5e-4, 1e-3]])
    a.contour(g, g, psi, levels=np.unique(levels), colors="k", linewidths=0.7, linestyles="solid")
    a.set_title(f"Re = {re}")
    a.set_aspect("equal")
fig.tight_layout()
fig.savefig("results/streamlines.png", dpi=170)
