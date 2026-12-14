"""Render the attribution and paired distribution diagnostics from saved tables."""
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt

from src.mcmillan import NAMES

CASES = ["native", "stars", "stars_rms", "gas", "both", "mass_only"]
LABELS = ["McMillan", "Smooth stars", "Stars, rms matched", "Gaussian gas", "Both smooth", "Mass only"]
COLORS = ["#15466d", "#77a2c3", "#a44b18", "#e69a54", "#467962", "#97989e"]


def plot(folder):
    ref = pd.read_csv(folder/"reference.csv").set_index("case")
    parts = pd.read_csv(folder/"components.csv")
    ens = pd.read_csv(folder/"ensemble.csv.gz")
    pairs = pd.read_csv(folder/"interference.csv").set_index("case")
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "font.size": 10, "axes.titleweight": "bold"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 4.5), width_ratios=[1.32, 1], layout="constrained")
    fig.suptitle("What supplies the lower sideband?   •   Reference Solar state", fontsize=15)
    left = np.zeros(5)
    for name, label, color in zip(NAMES, ["Thin stars", "Thick stars", "H I", "H₂", "Bulge", "Halo"], COLORS):
        data = parts[parts.component==name].set_index("case").loc[CASES[:5]]
        x = data.share.to_numpy()*ref.loc[CASES[:5]].amplitude.to_numpy()*100
        a.barh(LABELS[:5], x, height=.54, left=left, label=label, color=color)
        left += x
    for i, x in enumerate(left):
        a.text(x+.014, i, f"{x:.3f}%", va="center", fontsize=9)
    a.invert_yaxis()
    a.set_xlim(0, max(left)*1.21)
    a.set_xlabel("Signed projection on the total (% of mean tide)")
    a.set_title("Contributions at each model’s frequency", loc="left")
    a.legend(ncols=3, loc="upper left", bbox_to_anchor=(0, -.17), frameon=False, fontsize=9)
    a.set_axisbelow(True)
    a.grid(axis="x", alpha=.15)
    keys = ["thin", "thick", "HI", "H2"]
    lab = ["Thin", "Thick", "H I", "H₂"]
    terms = np.full((4, 4), np.nan)
    for i, key in enumerate(keys):
        for j in range(i+1, 4):
            terms[j, i] = pairs.loc["native", key+"_"+keys[j]]
        mod = parts[(parts["case"]=="native") & (parts.component==key)].modulus.iloc[0]
        terms[i, i] = mod**2
    terms *= 100/ref.loc["native", "power"]
    b.imshow(terms, cmap="Blues", vmin=0, vmax=35)
    for i, j in zip(*np.where(np.isfinite(terms))):
        b.text(j, i, f"{terms[i,j]:.2f}", ha="center", va="center",
               color="white" if terms[i,j]>17 else "#172c3b")
    b.set(xticks=np.arange(4), xticklabels=lab, yticks=np.arange(4), yticklabels=lab)
    b.set_title("McMillan line power (%)", loc="left")
    b.set_xlabel("Individual power on diagonal\nPair interference below, each pair once")
    fig.savefig(folder/"attribution.png", dpi=165)
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(12, 4.5), sharey=True, layout="constrained")
    fig.suptitle("Static Galactic tides   •   512 paired draws per model", fontsize=15)
    for ax, key, scale, title, label in zip(axes, ["period_myr", "amplitude", "phi400"], [1, 100, 1],
            ["Lower sideband", "Amplitude at its own period", "Vertical potential difference"],
            ["Period (Myr)", "% of mean compression", "At 400 pc (km²/s²)"]):
        for i, name in enumerate(CASES):
            x = ens[ens.case==name][key].to_numpy()*scale
            q = np.quantile(x, [.05, .25, .5, .75, .95])
            color = "#15466d" if i in (0, 5) else "#a44b18"
            ax.plot(q[[0,4]], [i,i], lw=1.4, color=color)
            ax.plot(q[[1,3]], [i,i], lw=6, solid_capstyle="round", color=color)
            ax.scatter(q[2], i, s=26, color="white", edgecolors=color, zorder=4)
        ax.set_title(title, loc="left", fontsize=11)
        ax.set_xlabel(label)
        ax.set_yticks(range(6), LABELS)
        ax.grid(axis="x", alpha=.16)
        ax.axhline(4.5, color="#afb7bd", lw=.8, ls="--")
        ax.set_ylim(5.6, -.6)
    axes[0].axvspan(26, 27, color="#e3cdad", alpha=.45)
    axes[2].axvspan(301.8-12, 301.8+12, color="#73b998", alpha=.24)
    fig.supxlabel("Points show medians. Thick and thin lines cover 50% and 90% of draws.  "
                  "Shading marks 26–27 Myr and the Gaia spiral estimate ±2 quoted errors.", fontsize=9)
    fig.savefig(folder/"uncertainty.png", dpi=165)
    plt.close(fig)
