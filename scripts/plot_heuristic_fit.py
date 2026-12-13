"""Plot empirical minimal carry-optimal Goldbach exceptions a(1)..a(13) + a(14) bracket
against Theorem 2 lower bound ((1 - o(1)) ln ln N) and the unproved PNT heuristic ((2 / ln 2) ln ln N).
"""
import math
import matplotlib.pyplot as plt
import numpy as np

# Verified minimal terms a(1)..a(13)
EXACT_A = [
    (1, 6),
    (2, 12),
    (3, 52),
    (4, 62),
    (5, 188),
    (6, 1448),
    (7, 5342),
    (8, 14992),
    (9, 105274),
    (10, 689072),
    (11, 21852554),
    (12, 743309774),
    (13, 4706638234),
]
A14_LB = 150_005_088_256
A14_UB = 27_047_582_238_874


def main():
    ws = np.array([w for w, _ in EXACT_A], dtype=float)
    ns = np.array([n for _, n in EXACT_A], dtype=float)
    llns = np.log(np.log(ns))

    slope_heur = 2.0 / math.log(2.0)  # ~2.88539
    x_grid = np.linspace(llns.min() - 0.15, math.log(math.log(A14_UB)) + 0.25, 200)

    # Empirical ordinary least squares through exact data a(2)..a(13)
    coef = np.polyfit(llns[1:], ws[1:], 1)

    fig, ax = plt.subplots(figsize=(8.2, 5.2), dpi=150)

    ax.scatter(llns, ws, color="#1f77b4", s=55, zorder=5, label=r"Exact $a(1)\dots a(13)$")
    for w, n in EXACT_A:
        if w in (1, 2, 4, 8, 11, 12, 13):
            ax.annotate(f"a({w})", (math.log(math.log(n)), w),
                        textcoords="offset points", xytext=(6, -4), fontsize=8, color="#1f77b4")

    # Bracket for a(14): lower bound (deterministic shard) to upper bound (heuristic orbit)
    x_lb = math.log(math.log(A14_LB))
    x_ub = math.log(math.log(A14_UB))
    ax.plot([x_lb, x_ub], [14, 14], color="#d62728", linewidth=2.5, zorder=4)
    ax.scatter([x_lb], [14], marker=">", s=75, color="#d62728", zorder=5,
               label=r"$a(14) > 1.50\times 10^{11}$ (exhaustive shards)")
    ax.scatter([x_ub], [14], marker="D", s=55, color="#ff7f0e", zorder=5,
               label=r"Heuristic orbit UB($14$) $= 2.70\times 10^{13}$")

    # Proved Theorem 2 asymptotic slope: (1 - o(1)) ln ln N
    ax.plot(x_grid, 1.0 * x_grid, linestyle="--", color="#2ca02c", linewidth=1.8,
            label=r"Theorem 2 proved asymptotic slope: $1.0 \cdot \ln\ln N$")

    # Unproved PNT heuristic curve: (2 / ln 2) ln ln N + c (anchored visually or zero intercept)
    ax.plot(x_grid, slope_heur * x_grid + 2.0, linestyle="-.", color="#9467bd", linewidth=1.8,
            label=r"Heuristic PNT slope (conjecture): $\frac{2}{\ln 2}\ln\ln N + 2$ ($\approx 2.89\ln\ln N$)")

    ax.plot(x_grid, coef[0] * x_grid + coef[1], linestyle=":", color="#555555", linewidth=1.5,
            label=rf"Empirical OLS fit ($w=2\dots 13$): ${coef[0]:.2f}\ln\ln N {coef[1]:+.2f}$")

    ax.set_xlabel(r"$\ln\ln a(w)$", fontsize=11)
    ax.set_ylabel(r"Binary Weight $w = \mathrm{pop}(a(w) - 2)$", fontsize=11)
    ax.set_title(r"Extremal Exception Growth $a(1)\dots a(13)$ vs. Theorem 2 & PNT Heuristic", fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", fontsize=8.5, frameon=True)
    fig.tight_layout()
    fig.savefig("figures/wmax_heuristic_fit.png", dpi=150)
    print(f"Saved figures/wmax_heuristic_fit.png (OLS slope={coef[0]:.4f}, heuristic={slope_heur:.4f})")


if __name__ == "__main__":
    main()
