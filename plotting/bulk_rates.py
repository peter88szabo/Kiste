"""Independent comparison with the published LIM1 stationary-rate approximations."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from plotting.chamber import INK, MUTED, PALETTE


def sb4(temperature, ktr):
    """Peeters et al. (2014), SI Section S4, Eqs. SB4 I and II."""
    t, k = np.broadcast_arrays(np.asarray(temperature), np.asarray(ktr))
    if ((t < 290) | (t > 305) | (k < .01) | (k > .10)).any():
        raise ValueError("Use the common range 290–305 K and ktr = 0.01–0.10 s^-1")
    first = 9.498e7*np.exp(-7009/t) + 1.791e-7*np.exp(3722.5/t)*k
    second = 3.802e13*np.exp(-10745/t) + 5.816e-2*np.exp(476.3/t)*k
    return first, second


def bulk_figure(root):
    path = root/"bulk_rates.csv"
    if not path.is_file():
        return None
    all_rates = pd.read_csv(path)
    dest = root/"reports"
    compare = all_rates.query("model == 'lim1' and T_K <= 305").copy()
    compare["SB4_C1_s"], compare["SB4_C4_s"] = sb4(compare.T_K, compare.ktr_s)
    compare["SB4_total_s"] = .62*compare.SB4_C1_s + .31*compare.SB4_C4_s
    compare["difference_pct"] = 100*(compare.bulk_peeters_weights_s/compare.SB4_total_s - 1)
    compare.to_csv(dest/"lim1_sb4.csv", index=False)
    fig, grid = plt.subplots(2, 1, figsize=(8.5, 8.3))
    fig.subplots_adjust(left=.116, right=.965, bottom=.105, top=.827, hspace=.45)
    fig.text(.055,.964, "Bulk 1,6-H rates under a common peroxy sink", fontsize=15, color=INK,
             weight="bold", va="top")
    fig.text(.055,.912, "For each family, a single loss rate applies to E, β and Z in addition to the H shifts.",
             color=MUTED, fontsize=10)
    ax = grid[0]
    for temp, color in [(290,"#4f5c99"),(295,"#2273a8"),(298,"#008570"),(300,"#ab6f13"),(305,"#ae3725")]:
        d = compare[compare.T_K==temp]
        ax.plot(d.ktr_s, d.bulk_peeters_weights_s*1.e3, color=color, lw=1.65, label=f"{temp} K")
        ax.plot(d.ktr_s, d.SB4_total_s*1.e3, color=color, ls="--", lw=1.)
    ax.set_title("LIM1    /    Stationary calculation (solid) and Peeters SB4 (dashed)", color=INK,
                 loc="left", weight="bold", pad=10, fontsize=10.4)
    ax.legend(loc="upper left", ncol=3, frameon=False, handlelength=2, columnspacing=1.5)
    ax.set_ylim(0,29)
    ax = grid[1]
    for model in ["novelli_mcm","m1","m2","lim1","lim2"]:
        d = all_rates[(all_rates.model==model) & (all_rates.T_K==298)]
        name,color,ls = PALETTE[model]
        if model == "m2":
            name = "M2 and M3"
        ax.plot(d.ktr_s, d.bulk_york_weights_s*1.e3, lw=1.8, ls=ls, color=color, label=name)
    ax.set_title("Mechanism comparison at 298 K    /    York OH branching fractions", color=INK,
                 loc="left", weight="bold", pad=10, fontsize=10.4)
    ax.legend(loc="upper left", ncol=3, frameon=False, handlelength=2, columnspacing=1.6)
    ax.set_ylim(bottom=0, top=ax.get_ylim()[1]*1.23)
    for ax in grid:
        ax.set_xlim(.010,.100)
        ax.set_ylabel("Bulk 1,6-H (10⁻³ s⁻¹)")
        ax.set_xlabel("Common peroxy loss rate (s⁻¹)")
        ax.grid(axis="y", alpha=.28, lw=.55)
    fig.text(.055,.015, "Top weights are 0.62 and 0.31. Bottom weights are 0.576 and 0.340. M2 and M3 have identical primary rates.",
             fontsize=8.5, color=MUTED)
    fig.savefig(dest/"bulk_rates.png", dpi=210)
    fig.savefig(dest/"bulk_rates.pdf")
    plt.close(fig)
    return compare
