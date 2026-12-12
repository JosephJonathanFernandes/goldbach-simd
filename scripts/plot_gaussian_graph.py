"""Generate figures/gaussian_and_graph.png: Gaussian b=1 transition & G_1(2^24) Mod-3 Disconnection."""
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

# Left panel: Gaussian b=1 (N=10^7) vs Binary Goldbach (N=10^8)
w_g1 = np.arange(1, 13)
f_g1 = np.array([
    100.0, 97.60956, 90.92486, 82.60767, 71.59562, 57.69308,
    39.39650, 21.14998, 7.59752, 1.47733, 0.08824, 0.00065
])
w_bin = np.arange(1, 12)
f_bin = np.array([
    100.0, 96.91358, 89.59627, 80.91863, 65.24406, 46.52921,
    25.86645, 9.59283, 1.85050, 0.09584, 0.00034
])

ax1.semilogy(w_g1, f_g1, "D-", color="#d2a8ff", lw=2.3, ms=6.2,
             label=r"Gaussian $b=1$ ($a^2+1$ primes, $N=10^7$): 0 exc. $w \geq 13$")
ax1.semilogy(w_bin, f_bin, "o-", color="#58a6ff", lw=2.2, ms=6.0,
             label=r"Binary Goldbach ($N=10^8$): 0 exc. $w \geq 12$")
ax1.set_xlim(0.6, 14.2)
ax1.set_ylim(1e-4, 220)
ax1.set_xticks(range(1, 15))
ax1.set_xlabel(r"Binary Weight $w$ ($\mathrm{pop}(n)$ for Gaussian, $\mathrm{pop}(n-2)$ for Binary)")
ax1.set_ylabel("Exception Rate (%) — Log Scale")
ax1.set_title(r"Zero-Carry Gaussian Goldbach ($a^2+1$ Primes) Phase Transition")
ax1.grid(True, which="both")
ax1.legend(loc="lower left", facecolor="#0d1117", edgecolor="#30363d", fontsize=8.8)

# Right panel: Exact Mod-3 Disconnection strips of G_1(2^20) computed on the fly for clean histogram
N_C = 1 << 20
is_p = bytearray(b"\x01") * (N_C + 1)
is_p[0] = is_p[1] = 0
for p in range(2, int(N_C ** 0.5) + 1):
    if is_p[p]:
        is_p[p * p : N_C + 1 : p] = b"\x00" * ((N_C - p * p) // p + 1)

counts = {}
for x in range(3, N_C, 2):
    if is_p[x]:
        d = (x & 0x55555555).bit_count() - (x & 0xAAAAAAAA).bit_count()
        counts[d] = counts.get(d, 0) + 1

ds = np.arange(-8, 9)
vals = np.array([counts.get(int(d), 0) for d in ds])
bar_cols = [
    "#ffa657" if d == 0 else (
        "#f78166" if d % 3 == 0 else (
            "#3fb950" if abs(d) <= 2 else "#58a6ff"
        )
    )
    for d in ds
]
ax2.bar(ds, vals, color=bar_cols, edgecolor="#30363d", width=0.72)
for wall in (-6, -3, 3, 6):
    ax2.axvline(wall, color="#f78166", ls="--", lw=1.6, alpha=0.9)
ax2.annotate(
    "p = 3 (d = 0)\nUnique bridge!",
    xy=(0, 300), xytext=(-2.6, 13500),
    arrowprops=dict(arrowstyle="->", color="#ffa657", lw=1.6),
    fontsize=8.8, color="#ffa657", fontweight="bold",
    bbox=dict(boxstyle="round,pad=0.3", fc="#1f242c", ec="#ffa657", lw=1)
)
ax2.text(3.15, 16500, "Mod-3 wall\n(d = +3:\n0 primes)", color="#f78166", fontsize=8.3, fontweight="bold")
ax2.text(-5.85, 16500, "Mod-3 wall\n(d = -3:\n0 primes)", color="#f78166", fontsize=8.3, fontweight="bold")

ax2.set_xticks(ds)
ax2.set_xlabel(r"Signed Bit-Parity Imbalance $d(p) = w_{\mathrm{even}}(p) - w_{\mathrm{odd}}(p)$")
ax2.set_ylabel(r"Odd Primes in Strip ($N = 2^{20}$)")
ax2.set_title(r"Mod-3 Disconnection Theorem for 1-Bit-Flip Graph $\mathcal{G}_1$")
ax2.grid(True, axis="y")

plt.tight_layout()
plt.savefig("figures/gaussian_and_graph.png")
plt.close()
print("Saved figures/gaussian_and_graph.png")
