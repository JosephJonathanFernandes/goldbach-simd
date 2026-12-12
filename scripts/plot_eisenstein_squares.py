"""Generate figures/eisenstein_and_squares.png: Eisenstein vs Gaussian vs Binary & Mod-16 Squares Law."""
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

# Left panel: Eisenstein b=1 vs Gaussian b=1 vs Binary Goldbach
w11 = np.arange(1, 12)
w12 = np.arange(1, 13)
f_eis = np.array([
    100.0, 96.81275, 91.56069, 84.76100, 74.33583, 56.71570,
    37.58020, 17.21489, 4.83510, 0.51036, 0.01247
])
f_gau = np.array([
    100.0, 97.60956, 90.92486, 82.60767, 71.59562, 57.69308,
    39.39650, 21.14998, 7.59752, 1.47733, 0.08824, 0.00065
])
f_bin = np.array([
    100.0, 96.91358, 89.59627, 80.91863, 65.24406, 46.52921,
    25.86645, 9.59283, 1.85050, 0.09584, 0.00034
])

ax1.semilogy(w11, f_eis, "s-", color="#3fb950", lw=2.3, ms=6.0,
             label=r"Eisenstein $b=1$ ($a^2-a+1$, $N=10^7$): 0 exc. $w \geq 12$")
ax1.semilogy(w12, f_gau, "D-", color="#d2a8ff", lw=2.2, ms=6.0,
             label=r"Gaussian $b=1$ ($a^2+1$, $N=10^7$): 0 exc. $w \geq 13$")
ax1.semilogy(w11, f_bin, "o--", color="#58a6ff", lw=2.0, ms=5.5,
             label=r"Rational Binary Goldbach ($N=10^8$): 0 exc. $w \geq 12$")
ax1.set_xlim(0.6, 13.8)
ax1.set_ylim(1e-4, 220)
ax1.set_xticks(range(1, 14))
ax1.set_xlabel(r"Binary Weight $w$ ($\mathrm{pop}(n)$ in $\mathbb{Z}[\omega], \mathbb{Z}[i]$; $\mathrm{pop}(n-2)$ in $\mathbb{Z}$)")
ax1.set_ylabel("Exception Rate (%) — Log Scale")
ax1.set_title(r"Zero-Carry Goldbach Across Rings: $\mathbb{Z}$ vs $\mathbb{Z}[\omega]$ vs $\mathbb{Z}[i]$")
ax1.grid(True, which="both")
ax1.legend(loc="lower left", facecolor="#0d1117", edgecolor="#30363d", fontsize=8.6)

# Right panel: Zero-Carry Lagrange 4-Squares Mod-16 Obstruction Law
r16 = np.arange(16)
pct = np.array([20.5, 47.6, 0.0, 0.0, 57.9, 62.1, 0.0, 0.0, 0.0, 46.7, 0.0, 0.0, 0.0, 60.7, 0.0, 0.0])
cols = ["#3fb950" if v > 0 else "#f78166" for v in pct]
bars = ax2.bar(r16, pct, color=cols, edgecolor="#30363d", width=0.72)
for b, v in zip(bars, pct):
    if v > 0:
        ax2.text(b.get_x() + b.get_width() / 2, v + 1.2, f"{v:.1f}%",
                 ha="center", va="bottom", fontsize=7.8, color="#e6edf3")
ax2.text(7.5, 56, "10 of 16 classes mod 16\nare 100% OBSTRUCTED\n(bit 1 never set in x²;\nbit 3 requires bit 0)",
         ha="center", va="center", color="#f78166", fontsize=8.8, fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.35", fc="#1f242c", ec="#f78166", lw=1))
ax2.set_xticks(r16)
ax2.set_ylim(0, 72)
ax2.set_xlabel(r"Residue Class $n\ \mathrm{mod}\ 16$")
ax2.set_ylabel("Zero-Carry 4-Square Representability (%)")
ax2.set_title(r"Zero-Carry Lagrange 4-Squares Mod-16 Obstruction Law ($N = 10^6$)")
ax2.grid(True, axis="y")

plt.tight_layout()
plt.savefig("figures/eisenstein_and_squares.png")
plt.close()
print("Saved figures/eisenstein_and_squares.png")
