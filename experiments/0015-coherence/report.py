"""Family-specific endpoint decisions, time profiles and reference diagnostics."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.phase_coherence import circular, wrap
from src.vertical_refit import quantiles

LABELS = {"exp": "Exponential", "core": "Rounded", "sech": "Smooth",
          "sech_gas": "Smooth with alternative gas"}
COLORS = {"static": "#465361", "bar": "#1c6796", "tilt": "#16806a", "both": "#ad4825"}


def panels(root, cfg, curves, blocks):
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.2), sharex=True, sharey=True)
    for ax, fam in zip(axes.ravel(), cfg["families"]):
        sub = curves[curves.fit == fam]
        for name in ("bar", "tilt", "both", "static"):
            g = sub[sub.scenario == name].sort_values("lag")
            if name != "static":
                ax.plot(g.lag, g.paired_R, color=COLORS[name], lw=2, label=name.capitalize())
            else:
                ax.plot(g.lag, g.fixed_R, "--", color=COLORS[name], lw=1.4,
                        label="Static vs 26.46 Myr")
        blk = blocks[(blocks.fit == fam) & (blocks.scenario == "both")]
        band = blk.groupby("lag").paired_R.agg(["min", "max"])
        ax.fill_between(band.index, band["min"], band["max"], color=COLORS["both"], alpha=.12)
        both = sub[sub.scenario == "both"]
        ax.plot(both.lag, both.clock_R, ":", color="#48275b", lw=2.2, label="Both, orbital phase")
        ax.axhline(.8, color="#9da9b4", lw=.8)
        ax.set_title(LABELS[fam], loc="left", fontsize=11)
        ax.set_xticks([0, 125, 250, 375, 500])
        ax.set_ylim(0, 1.035)
        ax.set_xlim(0, 500)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=.15)
    fig.suptitle("How much of the initial tidal phase survives?", x=.035, y=.97,
                 ha="left", fontsize=15)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper left",
               bbox_to_anchor=(.025, .93), frameon=False, ncol=5, fontsize=9)
    fig.supylabel("Phase concentration", x=.025, fontsize=11)
    fig.supxlabel("Lookback time (Myr)", y=.093, fontsize=11)
    fig.subplots_adjust(top=.8, bottom=.18, left=.09, right=.974, hspace=.28, wspace=.12)
    fig.text(.03, .032, "Solid curves compare each perturbation to its own static orbit. "
             "Shading spans four sample blocks. The horizontal rule marks 0.8.", fontsize=9)
    fig.savefig(root/"coherence.png", dpi=165)
    plt.close(fig)

    fig, axs = plt.subplots(1, 2, figsize=(10.6, 4.65), sharey=True)
    for ax, lag in zip(axs, cfg["lags_myr"]):
        d = curves[(curves.lag == lag) & (curves.fit != "reference")]
        for j, name in enumerate(cfg["scenarios"][1:]):
            part = d[d.scenario == name]
            for key, color, off in [("paired", "#b85525", -.12), ("clock", "#285b89", .12)]:
                x = part[key+"_within"]
                ax.plot([min(x), max(x)], [j+off, j+off], color=color, alpha=.6, lw=1.4)
                ax.scatter(x, np.full(4, j+off), s=27, color=color, edgecolor="white", lw=.45)
        ax.axvline(.8, lw=1., color="#687583", ls="--")
        ax.set_yticks(range(8), ["Slowing bar", "Tilt", "Both", "Constant speed + tilt",
                                "Fast bar + tilt", "Stronger bar + tilt", "Bar + reverse tilt",
                                "Bar + fading tilt"])
        ax.set_ylim(7.6, -.6)
        ax.set_title(f"{lag} Myr", fontsize=11, loc="left")
        ax.set_xlim(-.02, 1.02)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="x", alpha=.16)
    fig.subplots_adjust(left=.20, right=.965, bottom=.20, top=.79, wspace=.14)
    fig.suptitle("Fraction within one eighth of a cycle of the paired static phase",
                 x=.03, ha="left", fontsize=14)
    fig.text(.03, .048, "Orange shows tidal estimates and blue shows crossing-based estimates. "
             "Each dot represents one mass family. Dashes mark 80%.", fontsize=9)
    fig.savefig(root/"retention.png", dpi=165)
    plt.close(fig)


def report(root, cfg, curves, endpoints, blocks):
    panels(root, cfg, curves, blocks)
    tests = cfg["tests"]
    rows = []
    for (family, name), g in curves.groupby(["fit", "scenario"]):
        if family == "reference":
            continue
        centres = g[g.lag.isin([0, *cfg["lags_myr"]])]
        usable = centres.static_error_within.min() >= tests["fraction"]
        for method, keys in [("paired", ["paired", "clock"]), ("fixed", ["fixed", "clock_fixed"])]:
            table = centres[centres.lag > 0]
            r = min(table[k+"_R"].min() for k in keys)
            frac = min(table[k+"_within"].min() for k in keys)
            rows.append(dict(fit=family, scenario=name, method=method, min_R=r, min_within=frac,
                             static_recovery=centres.static_error_within.min(),
                             strong=bool(usable and r >= tests["resultant"] and frac >= tests["fraction"])))
    decisions = pd.DataFrame(rows)
    decisions.to_csv(root/"decisions.csv", index=False, lineterminator="\n")
    # Independent check restricted to the requested past intervals.
    tab = endpoints[endpoints.lag == 500].copy()
    keys = ["fit", "block", "draw", "proposal"]
    static = tab[tab.scenario == "static"][keys+["half_shift"]]
    tab = tab.merge(static.rename(columns={"half_shift": "static_half"}), on=keys,
                    validate="many_to_one")
    halves = []
    for (family, name), g in tab.groupby(["fit", "scenario"]):
        w = g.weight.to_numpy()
        delta = wrap(g.half_shift.to_numpy()-g.static_half.to_numpy())
        R, mu, within = circular(delta, w, tests["phase_cycles"])
        row = dict(fit=family, scenario=name, half_R=R, mean_shift=mu, half_within=within)
        for k in ("first_amp_pct", "last_amp_pct", "whole_amp_pct"):
            row[k] = quantiles(g[k].to_numpy(), w, [.5])[0]
        halves.append(row)
    pd.DataFrame(halves).to_csv(root/"intervals.csv", index=False, lineterminator="\n")
    ref = endpoints[endpoints.fit == "reference"]
    ref.to_csv(root/"reference_phases.csv", index=False, lineterminator="\n")
    return dict(strong_families=decisions.groupby(["method", "scenario"]).strong.sum().unstack()
                .to_dict(orient="index"), min_static_recovery=decisions.static_recovery.min())
