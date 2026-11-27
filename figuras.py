"""Genera las figuras del artículo a partir de resultados.json (300 ppp, ancho de columna IEEE)."""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

RES, OUT = sys.argv[1], sys.argv[2]
d = json.load(open(RES, encoding="utf-8"))

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["DejaVu Serif"], "font.size": 7.5,
    "axes.titlesize": 8, "axes.labelsize": 7.5, "legend.fontsize": 6.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
    "axes.spines.right": False, "axes.edgecolor": "#666666", "axes.linewidth": 0.6,
    "xtick.color": "#444444", "ytick.color": "#444444", "axes.labelcolor": "#191919",
    "grid.color": "#e3e3e3", "grid.linewidth": 0.5, "savefig.dpi": 300,
})
COL = {"Bisección": "#257de0", "Falsa posición": "#f47230", "Illinois": "#00b894",
       "Newton-Raphson": "#f2a600", "Secante": "#ee7fac", "Brent": "#008a17"}
MK = {"Bisección": "o", "Falsa posición": "s", "Illinois": "^", "Newton-Raphson": "D",
      "Secante": "v", "Brent": "P"}
LS = {"Bisección": "-", "Falsa posición": "--", "Illinois": "-.", "Newton-Raphson": "-",
      "Secante": ":", "Brent": "--"}
W = 3.45  # pulgadas, ancho de una columna IEEE

# Fig. 1: historial de error (f1 y f8)
fig, axs = plt.subplots(2, 1, figsize=(W, 4.1), sharex=True)
for ax, nom, tit in zip(axs, ["f1", "f8"], ["(a) $f_1(x)=x^3+4x^2-10$", "(b) $f_8(x)=e^{x^2+7x-30}-1$"]):
    for met, errs in d["curvas"][nom].items():
        e = np.array(errs[:60], dtype=float)
        e = np.where(e < 1e-40, np.nan, e)
        k = np.arange(1, len(e) + 1)
        ax.semilogy(k, e, LS[met], color=COL[met], lw=1.3, marker=MK[met], ms=3.2,
                    markevery=max(1, len(e) // 12), label=met)
    ax.axhline(2.2e-16, color="#999999", lw=0.6, ls=(0, (2, 2)))
    ax.text(1, 5e-16, r"$\varepsilon_{mach}$", ha="left", va="bottom", fontsize=6.5, color="#666666")
    ax.set_ylim(1e-40, 1e2)
    ax.set_xlim(0, 60)
    ax.set_title(tit, loc="left")
    ax.grid(True, axis="y")
    ax.set_ylabel(r"$|x_k-\alpha|$")
axs[1].set_xlabel("Iteración $k$")
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.01), columnspacing=1.0)
fig.tight_layout(h_pad=0.8, rect=(0, 0.08, 1, 1))
fig.savefig(f"{OUT}/fig1_convergencia.png", bbox_inches="tight")
plt.close(fig)

# Fig. 2: robustez frente al punto inicial
rob = d["robustez"]
funs = [f"f{i}" for i in range(1, 11)]
fig, ax = plt.subplots(figsize=(W, 2.1))
x = np.arange(len(funs))
wb = 0.36
for i, met in enumerate(["Newton-Raphson", "Secante"]):
    vals = [100 * next(r["exito"] for r in rob if r["f"] == f and r["metodo"] == met) for f in funs]
    hatch = None if i == 0 else "////"
    ax.bar(x + (i - 0.5) * (wb + 0.02), vals, wb, color=COL[met], edgecolor="white", linewidth=0.6,
           hatch=hatch, label=met)
ax.set_xticks(x, [f"$f_{{{i}}}$" for i in range(1, 11)])
ax.set_ylabel("Tasa de éxito (%)")
ax.set_ylim(0, 105)
ax.grid(True, axis="y")
ax.legend(frameon=False, loc="lower left", ncol=2, bbox_to_anchor=(0, 1.0))
fig.tight_layout()
fig.savefig(f"{OUT}/fig2_robustez.png", bbox_inches="tight")
plt.close(fig)

# Fig. 3: tasa de pérdida máxima tolerable vs RTT
rtt = np.array(d["rtts"]) * 1000
fig, ax = plt.subplots(figsize=(W, 2.2))
estilos = {"1 Mb/s": ("#257de0", "o", "-"), "5 Mb/s": ("#f47230", "s", "--"), "25 Mb/s": ("#00b894", "^", "-.")}
for etq, vals in d["tcp_curvas"].items():
    c, m, ls = estilos[etq]
    ax.semilogy(rtt, np.array(vals) * 100, ls, color=c, marker=m, ms=3, markevery=4, lw=1.4, label=etq)
    ax.text(rtt[-1] + 4, vals[-1] * 100, etq, va="center", fontsize=6.5, color="#191919")
ax.set_xlim(0, 335)
ax.set_xlabel("Tiempo de ida y vuelta, RTT (ms)")
ax.set_ylabel("Pérdida máxima tolerable $p^*$ (%)")
ax.grid(True, which="major", axis="y")
fig.tight_layout()
fig.savefig(f"{OUT}/fig3_tcp.png", bbox_inches="tight")
plt.close(fig)

# Fig. 4: costo (evaluaciones de función) en el dimensionamiento Erlang B
fig, ax = plt.subplots(figsize=(W, 2.2))
for met, v in d["erlang"].items():
    A = [r["A"] for r in v]
    ne = [r["nevals"] for r in v]
    ax.plot(A, ne, LS[met], color=COL[met], marker=MK[met], ms=3.2, lw=1.3, label=met)
ax.set_xlabel("Tráfico ofrecido $A$ (Erlang)")
ax.set_ylabel("Evaluaciones de cuadratura")
ax.set_ylim(0, 75)
ax.grid(True, axis="y")
ax.legend(frameon=False, ncol=3, loc="upper left", bbox_to_anchor=(0, 1.03), columnspacing=0.8, handlelength=2.2)
fig.tight_layout()
fig.savefig(f"{OUT}/fig4_erlang.png", bbox_inches="tight")
plt.close(fig)
print("figuras listas")
