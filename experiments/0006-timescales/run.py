"""A scale inventory. Frequencies are inertial unless relative motion is explicit."""
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt

from src.records import Run
from src.galactic import K, G, harmonic_gap


def main():
    run = Run("0006-timescales")
    c = run.config
    omega = c["vc"]/c["radius"]
    kappa = np.sqrt(2*omega*(omega+c["slope"]))
    period = lambda freq: 2*np.pi*1000/(K*abs(freq))
    gap = harmonic_gap(c["density"], vc=c["vc"], radius=c["radius"], slope=c["slope"])
    rows = []

    def add(name, value, kind, source):
        rows.append(dict(process=name, myr=value, kind=kind, mechanism=source,
                         in_1_to_500=bool(1 <= value <= 500)))

    add("Circular revolution", period(omega), "cycle", "M01")
    add("Radial epicycle", period(kappa), "cycle", "M01")
    add("Vertical oscillation", 2*gap, "cycle", "M01")
    add("Plane passage spacing", gap, "cycle", "M01")
    for m, speeds, what in [(2, c["bar_speeds"], "Bar"), (4, c["spiral_speeds"], "Arms")]:
        for speed in speeds:
            add(f"{what}, m={m}, speed {speed:g}", period(m*(omega-speed)), "beat", "M02")
    for a in c["au"]:
        add(f"Comet, {a:,} au", a**1.5/1e6, "cycle", "M04")
        add(f"Aphelion to perihelion, {a:,} au", .5*a**1.5/1e6, "delay", "M04")
    for p, label in zip(c["modulations"], ["Inclination envelope", "Eccentricity envelope"]):
        add(label, p, "reported", "M06")
    add("Example gas cloud", c["cloud_pc"]/(K*c["cloud_kms"]), "duration", "M09")
    add("Flyby, one impact parameter", c["flyby_pc"]/(K*c["flyby_kms"]), "duration", "M05")
    df = pd.DataFrame(rows)
    df.to_csv(run.folder / "scales.csv", index=False, lineterminator="\n")
    jacobi = (G*1e6/(4*omega**2-kappa**2))**(1/3)
    binary = {str(p): (p*1e6)**(2/3) for p in c["wide_binary_periods"]}
    fig, ax = plt.subplots(figsize=(9, 6), layout="constrained")
    order = df.sort_values("myr")
    for tag, color in zip(["cycle","beat","delay","duration","reported"],
                          ["#174d77","#ab5329","#38805d","#70478d","#616161"]):
        part = order[order.kind == tag]
        ax.scatter(part.myr, np.flatnonzero(order.kind == tag), label=tag, color=color, s=35)
    ax.set_yticks(np.arange(len(order)), order.process, fontsize=8)
    ax.set(xscale="log", xlabel="Time (Myr, logarithmic)", title="Astronomical scales and illustrative scenarios")
    ax.axvspan(1,500,color="#d3e1ec",alpha=.27)
    ax.grid(axis="x", alpha=.25)
    ax.legend(fontsize=8, loc="lower right")
    fig.savefig(run.folder/"scales.png", dpi=155)
    run.finish(dict(omega_kms_kpc=omega,kappa_kms_kpc=kappa,vertical_gap_myr=gap,
                    solar_jacobi_pc=jacobi, companion_a_au=binary), [])


if __name__ == "__main__":
    main()
