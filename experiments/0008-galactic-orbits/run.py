"""Paired ensembles in native physical units. No event data required."""
from pathlib import Path
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt

from src.records import Run, digest, read_json
from src.orbit import GalacticField, SmoothField, integrate, invariants, solar_draws, roots, summarize


def main():
    run = Run("0008-galactic-orbits")
    c = run.config
    draws = solar_draws(c)
    draws.to_csv(run.folder/"initial.csv",index_label="draw",lineterminator="\n")
    script = Path(__file__).with_name("prepare.py").relative_to(Path.cwd())
    inputs = [script, ".galpyrc"]
    allrows, allevents, stats, checks, tracks = [], [], [], {}, []
    fig, axes = plt.subplots(2,1,figsize=(10,6.7),layout="constrained")
    end, step = max(c["windows_myr"]), c["step_myr"]
    for name in [*c["fields"],"Smooth"]:
        print(name,flush=True)
        if name=="Smooth":
            field = SmoothField(c,draws)
            ref = SmoothField(c,draws.iloc[:1])
        else:
            field = ref = GalacticField(name)
            meta = field.path.with_suffix(".json")
            info = read_json(meta)
            if digest(script)!=info["script_sha256"] or digest(run.config_path)!=info["config_sha256"]:
                raise ValueError("Grid specification changed")
            inputs.extend([field.path,meta])
            if max(field.errors)>.001:
                raise ArithmeticError((name,field.errors))
        t,s = integrate(field, draws, end, step)
        check = invariants(field,s)
        if name!="Smooth":
            check["relative_R_z_force_errors"] = field.errors
        base = roots(t,s[2,:,0])
        for kind, model, dt in [("half_step", ref, step/2), ("coarser_grid",
                          GalacticField(name,2) if name!="Smooth" else None, step)]:
            if model is None:
                continue
            u,v = integrate(model, draws.iloc[:1], end, dt)
            other = roots(u,v[2,:,0])
            count = int((base<=500).sum())
            err = np.max(abs(other[:count]-base[:count]))
            check[kind+"_max_500_myr"] = err
            if kind=="half_step" and err>.05:
                raise ArithmeticError((name,kind,err))
        checks[name]=check
        tracks.append(pd.DataFrame(dict(model=name,age_myr=t,x=s[0,:,0],y=s[1,:,0],z=s[2,:,0])))
        for window in c["windows_myr"]:
            rows,events = summarize(t,s,window,c["comparison_myr"])
            rows["model"]=name
            allrows.append(rows)
            if window==end:
                events["model"]=name
                allevents.append(events)
            d = rows.iloc[1:]
            summary = dict(model=name,window_myr=window, n=len(d),mean_in_band=d.mean_in_band.sum(),
                           gaps_in_band=d.gaps_in_band.sum(),gaps=(d.crossings-1).sum(),
                           phase_R=abs(np.exp(2j*np.pi*d.final_phase).mean()))
            for col in ["gap","gap_sd","vertical_myr","radial_myr","azimuth_myr","height_pc","recent",
                        "timing_rms_cycles","gap_drift","r_min","r_max"]:
                summary.update({col+suffix:np.quantile(d[col],q)
                                for suffix,q in [("_lo",.05),("",.5),("_hi",.95)]})
            stats.append(summary)
        axes[0].plot(t,1000*s[2,:,0],label=name,lw=1.35)
        ages=events[events.draw==0].age_myr.to_numpy()
        axes[1].plot(.5*(ages[1:]+ages[:-1]),np.diff(ages),".-",lw=1.2,label=name)
    dfs = [pd.concat(allrows),pd.concat(allevents),pd.DataFrame(stats),pd.concat(tracks)]
    for fn,df in zip(("trajectories","crossings","summary","reference"),dfs):
        df.to_csv(run.folder/(fn+".csv"),index=False,lineterminator="\n",float_format="%.10g")
    for name in checks:
        d = dfs[0].query("model==@name and draw>0 and window_myr<=500")
        checks[name]["persistent_candidates"]=int((d.mean_in_band & (d.timing_rms_cycles<.25)).groupby(d.draw).all().sum())
    axes[0].set(xlim=(0,500),title="Solar height in static fields • reference initial state",ylabel="z (pc)")
    axes[0].axhline(0,color="grey",lw=.7)
    axes[0].legend(ncol=4,fontsize=8)
    axes[1].axhspan(*c["comparison_myr"], color="grey",alpha=.22,label="26–27 Myr")
    axes[1].set(xlim=(0,end),xlabel="Lookback time (Myr)",ylabel="Crossing gap (Myr)",
                title="Consecutive crossings • reference trajectories only")
    axes[1].legend(ncol=3,fontsize=8)
    fig.savefig(run.folder/"orbits.png",dpi=160)
    run.finish(checks,inputs)


if __name__ == "__main__":
    main()
