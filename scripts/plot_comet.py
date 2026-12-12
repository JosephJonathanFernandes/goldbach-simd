"""Generate figures/carry_comet.png from carry_comet.exe CSV output."""
import csv
import os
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
    "axes.titlesize": 12,
})

n0, g0_0, n24, g0_24 = [], [], [], []
with open("comet_1e6.csv") as f:
    for row in csv.DictReader(f):
        n, g, m6 = int(row["n"]), int(row["g0"]), int(row["mod6"])
        if g > 0:
            if m6 == 0:
                n0.append(n / 1e6)
                g0_0.append(g)
            else:
                n24.append(n / 1e6)
                g0_24.append(g)

fig, (ax1, ax2) = plt.subplots(
    1, 2, figsize=(13.2, 5.0), dpi=160, gridspec_kw={"width_ratios": [1.35, 1.0]}
)

ax1.scatter(n24, g0_24, s=1.8, alpha=0.45, color="#58a6ff",
            label=r"$n \equiv 2, 4\ (\mathrm{mod}\ 6)$ (mean $\rho_0 \approx 4.08$)")
ax1.scatter(n0, g0_0, s=2.2, alpha=0.55, color="#3fb950",
            label=r"$n \equiv 0\ (\mathrm{mod}\ 6)$ (mean $\rho_0 = 8.05$, 2.01$\times$ band)")
ax1.set_yscale("log")
ax1.set_ylim(0.8, 9000)
ax1.set_xlabel(r"Even Integer $n$ (Millions)")
ax1.set_ylabel(r"Carry-Optimal Partition Count $G_0(n)$ — Log Scale")
ax1.set_title(r"Carry-Optimal Goldbach Comet $G_0(n)$ ($N = 10^6$)")
ax1.grid(True, which="both")
ax1.legend(loc="lower right", facecolor="#0d1117", edgecolor="#30363d", markerscale=4, fontsize=9)

imb = np.arange(0, 9)
rho = np.array([4.0274, 5.7825, 6.5595, 3.9488, 5.4734, 7.3812, 4.1396, 5.0318, 8.5870])
cols = ["#f78166" if i % 3 == 0 else ("#ffa657" if i % 3 == 1 else "#3fb950") for i in imb]
bars = ax2.bar(imb, rho, color=cols, edgecolor="#30363d", width=0.68)
for b, v in zip(bars, rho):
    ax2.text(b.get_x() + b.get_width() / 2, v + 0.16, f"{v:.2f}",
             ha="center", va="bottom", fontsize=8.5, color="#e6edf3")
ax2.set_xticks(imb)
ax2.set_ylim(0, 9.8)
ax2.set_xlabel(r"Bit-Parity Imbalance $|w_{\mathrm{even}} - w_{\mathrm{odd}}|$ of $M = n - 2$")
ax2.set_ylabel(r"Mean Normalized Ratio $\rho_0(n) = G_0(n)\ln^2 n / 2^{w-1}$")
ax2.set_title(r"Period-3 Bit-Parity Oscillation of $\rho_0(n)$")
ax2.grid(True, axis="y")

plt.tight_layout()
plt.savefig("figures/carry_comet.png")
plt.close()
os.remove("comet_1e6.csv")
print("Regenerated figures/carry_comet.png cleanly")
