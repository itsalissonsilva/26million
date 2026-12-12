"""Local feasibility of fast plane crossings in smooth and thin disk models."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from matplotlib import pyplot as plt

from src.galactic import G, K, harmonic_gap, rho_for_gap, radial_term, finite_gap, direct_gap, razor_gap
from src.records import Run


def main():
    run = Run("0007-density")
    c = run.config
    z, w = c["z_pc"], c["W"]
    surface = c["surface_ref"]
    def setup(s):
        return dict(vc=c["vc"], radius=c["radius"], slope=s)
    req = pd.DataFrame([dict(gap_myr=p, slope=s, rho=rho_for_gap(p, **setup(s)))
                        for s in c["slopes"] for p in c["gaps"]])
    cases, thin = [], []
    for d in c["rho"]:
        for h in c["h_pc"]:
            for s in c["slopes"]:
                rad = radial_term(**setup(s))
                gap, amp, speed = finite_gap(z, w, d, h, rad)
                cases.append(dict(rho=d, h_pc=h, slope=s, harmonic=harmonic_gap(d, **setup(s)),
                                  finite=gap, zmax_pc=amp, plane_speed=speed))
        params = (d, 200., radial_term(**setup(-2)))
        nu = np.sqrt(4*np.pi*G*d-params[2])
        v0 = finite_gap(z, w, *params)[2]
        for height in c["thin_pc"]:
            def gap_at(m):
                return finite_gap(z, w, *params, m, height)[0]
            row = dict(rho=d, h_pc=height, gap_at_ref=gap_at(surface),
                       harmonic_at_ref=harmonic_gap(d+surface/(4*height), **setup(-2)),
                       razor_fixed_speed=razor_gap(v0, nu, surface))
            for p in c["gaps"]:
                row[f"surface_for_{p}"] = brentq(lambda m: gap_at(m)-p, 0., 200.)
            thin.append(row)
    cases, thin = pd.DataFrame(cases), pd.DataFrame(thin)
    for name, table in [("required", req), ("smooth", cases), ("thin", thin)]:
        table.to_csv(run.folder/(name+".csv"), index=False, lineterminator="\n")
    errors = []
    for h in [1, 10, 50]:
        for sig in [0, surface, 20]:
            args = (z, w, .1, 200., radial_term(**setup(-2)), sig, h)
            errors.append(abs(finite_gap(*args)[0]-direct_gap(*args)))
    if max(errors) > .0001:
        raise ArithmeticError(errors)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), layout="constrained")
    x = np.linspace(.06,.30,200)
    for s in c["slopes"]:
        axes[0].plot(x, harmonic_gap(x, **setup(s)), label=f"{s:+} km/s/kpc")
    axes[0].axvspan(.08,.12,color="#518781",alpha=.17, label="Density scenarios")
    axes[0].axhspan(26,27,color="#bc5a29",alpha=.25)
    axes[0].set(xlabel="Midplane density (M☉ pc⁻³)",ylabel="Crossing gap (Myr)",title="Small vertical excursions")
    for d in [.08,.1,.12]:
        t = thin[thin.rho == d]
        axes[1].fill_between(t.h_pc,t.surface_for_27,t.surface_for_26,alpha=.45,label=f"Background {d:.2f}")
    axes[1].axhline(surface,color="black",ls=":",label="EDR3 guide ≈ 5")
    axes[1].set(xlabel="Thin disk scale height (pc)",ylabel="Extra surface density (M☉ pc⁻²)",
                title="Finite orbit • required for 26–27 Myr")
    for ax in axes:
        ax.legend(fontsize=8)
        ax.grid(alpha=.18)
    fig.savefig(run.folder/"bounds.png", dpi=160)
    run.finish(dict(rho_range=[req.rho.min(),req.rho.max()], smooth_gaps=[cases.finite.min(),cases.finite.max()],
                    max_gap_error_myr=max(errors), min_gap_at_ref=thin.gap_at_ref.min(),
                    min_extra_for_27=thin.surface_for_27.min()), [])


if __name__ == "__main__":
    main()
