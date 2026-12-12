"""Generate figures/chen_and_flipk.png: Additive hierarchy (Chen->Twin) & Unified G_k Taxonomy."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "figure.facecolor": "#0d1117",
    "axes.facecolor": "#161b22",
    "axes.edgecolor": "#30363d",
    "axes.labelcolor": "#e6edf3",
    "text.color": "#e6edf3",
    "xtick.color": "#8b949e",
    "ytick.color": "#8b949e",
    "grid.color": "#21262d",
    "grid.linestyle": "--",
    "grid.alpha": 0.8,
    "font.size": 10.5,
    "axes.titleweight": "bold",
    "axes.titlesize": 11.8,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.0), dpi=160)

# Left panel: Chen vs Ternary vs Binary vs Twin at N = 10^8
w_ch = np.arange(1, 9)
f_ch = np.array([100.0, 79.93827, 55.39596, 30.44841, 10.58096, 1.81736, 0.09508, 0.00028])
w_te = np.arange(1, 11)
f_te = np.array([100.0, 100.0, 99.61180, 96.57217, 87.86153, 67.79612, 35.28210, 8.22773, 0.35274, 0.00035])
w_bi = np.arange(1, 12)
f_bi = np.array([100.0, 96.91358, 89.59627, 80.91863, 65.24406, 46.52921, 25.86645, 9.59283, 1.85050, 0.09584, 0.00034])
w_tw = np.arange(1, 18)
f_tw = np.array([100.0, 98.14815, 96.58385, 96.51084, 95.31495, 93.61350, 90.75370, 86.68857, 80.09846, 70.60762,
                 56.26912, 39.41043, 22.21834, 9.11802, 2.15026, 0.22991, 0.00483])

ax1.semilogy(w_ch, f_ch, "v-", color="#ffa657", lw=2.4, ms=6.5, label=r"Chen ($p + P_2$): 0 exc. $w \geq 9$ (99.965%)")
ax1.semilogy(w_te, f_te, "^-", color="#3fb950", lw=2.2, ms=6.0, label=r"Ternary ($p_1+p_2+p_3$): 0 exc. $w \geq 11$")
ax1.semilogy(w_bi, f_bi, "o-", color="#58a6ff", lw=2.2, ms=6.0, label=r"Binary Goldbach ($p+q$): 0 exc. $w \geq 12$")
ax1.semilogy(w_tw, f_tw, "s-", color="#f78166", lw=2.2, ms=5.8, label=r"Twin-Prime Goldbach: 0 exc. $w \geq 18$")

ax1.set_xlim(0.6, 18.5)
ax1.set_ylim(1e-4, 220)
ax1.set_xticks(range(1, 19))
ax1.set_xlabel(r"Binary Weight $w = \mathrm{popcount}(M)$")
ax1.set_ylabel("Exception Rate (%) — Log Scale")
ax1.set_title(r"Complete Carry-Optimal Hierarchy ($N = 10^8$): $w_{\mathrm{crit}} = 9, 11, 12, 18$")
ax1.grid(True, which="both")
ax1.legend(loc="lower left", facecolor="#0d1117", edgecolor="#30363d", fontsize=8.6)

# Right panel: Unified k-Bit-Flip Prime Graph G_k max distance & exact topology
ks = ["k = 1\n(Mod-3 strips)\n∞ comps", "k = 2\n(Evil/Od + Mod-6)\n6 comps", "k = 3\n(Bipartite)\n1 comp (100%)", "k = 4\n(Evil ⊔ Odious)\n2 comps (100%)"]
dists = [39, 9, 6, 4]
cols = ["#f78166", "#ffa657", "#3fb950", "#58a6ff"]
bars = ax2.bar(ks, dists, color=cols, edgecolor="#30363d", width=0.56)
for b, v in zip(bars, dists):
    ax2.text(b.get_x() + b.get_width() / 2, v + 0.9, f"dist = {v}",
             ha="center", va="bottom", fontsize=9.8, fontweight="bold", color="#e6edf3")
ax2.set_ylim(0, 45)
ax2.set_ylabel(r"Max BFS Distance from $p = 3$ (Giant Component)")
ax2.set_title(r"Unified $k$-Bit-Flip Prime Graph Taxonomy ($\mathcal{G}_1 \to \mathcal{G}_4$)")
ax2.grid(True, axis="y")

plt.tight_layout()
plt.savefig("figures/chen_and_flipk.png")
plt.close()
print("Saved figures/chen_and_flipk.png")
