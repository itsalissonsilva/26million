"""Resolve a post hoc candidate in static fields, without tuning any Solar parameters."""
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from scipy.signal import find_peaks

from src.records import Run, read_json
from src.orbit import C, GalacticField, SmoothField, integrate, solar_draws, roots
from src.tides import projection, weighted


def rates(t, s):
    x,y,z,vx,vy,_=s
    def rate(events):
        if len(events)<5:
            raise ValueError("Too few turning points")
        return .5/np.polyfit(np.arange(len(events)),events,1)[0]
    return rate(roots(t,z)),rate(roots(t,x*vx+y*vy))


def curvature(field,r,z):
    if isinstance(field,GalacticField):
        return field.s.ev(r,abs(z),dy=2)*C**2
    return field.nu2[0]*np.exp(-(r-field.r0)/field.rd)/np.cosh(z/(2*field.h))**2*C**2


def diagnose(c, name, case, times, y, fz, fr, span):
    T = c["length_myr"]
    freq = np.fft.rfftfreq(c["padding"],c["spacing_myr"])
    amps = abs(np.fft.rfft(weighted(y),c["padding"]))
    peaks = find_peaks(amps)[0]
    rows = []
    for k in c["orders"]:
        f = c["vertical_multiple"]*fz+k*fr
        j = peaks[np.argmin(abs(freq[peaks]-f))]
        offset = (freq[j]-f)*T
        parts = [projection(times[m],y[m],1/f) for m in (times<=T/2,times>=T/2)]
        row = dict(model=name,case=case,radial_span_kpc=span,vertical_myr=1/fz,radial_myr=1/fr,
                   radial_order=k,predicted_myr=1/f,fraction=abs(projection(times,y,1/f)),
                   half_shift_cycles=np.angle(parts[1]*parts[0].conjugate())/(2*np.pi))
        if abs(offset)<=2:
            row.update(local_max_myr=1/freq[j],offset_bins=offset,peak_fraction=amps[j])
        rows.append(row)
    return rows,freq,amps


def main():
    run=Run("0011-sideband")
    c=run.config
    cfg=read_json(c["orbits"])
    T=c["length_myr"]
    draws=solar_draws(cfg).iloc[:1]
    inputs=[c["orbits"],c["ensemble"]]
    sample=pd.read_csv(c["ensemble"])
    sample=sample[(sample.window_myr==1000)&(sample.draw>0)].copy()
    sample["sideband_myr"]=1/(c["vertical_multiple"]/sample.vertical_myr-1/sample.radial_myr)
    sample[["model","draw","sideband_myr"]].to_csv(run.folder/"ensemble.csv",index=False,lineterminator="\n")
    rows,checks=[],{}
    fig,axes=plt.subplots(2,2,figsize=(10,6),layout="constrained",sharex=True,sharey=True)
    for ax,name in zip(axes.flat,[*cfg["fields"],"Smooth"]):
        print(name,flush=True)
        field=SmoothField(cfg,draws) if name=="Smooth" else GalacticField(name)
        if name!="Smooth":
            inputs.extend([field.path,field.path.with_suffix(".json")])
        d=sample[sample.model==name].sideband_myr
        checks[name]=dict(in_band=int(d.between(26,27).sum()), q05_50_95=d.quantile([.05,.5,.95]).tolist())
        for case in ["reference","circular_start","half_step"]:
            ic=draws.copy()
            if case=="circular_start":
                R=ic.R_kpc.to_numpy()
                ic["U"]=0.
                ic["vphi"]=np.sqrt(R*field.gradient(R,0*R)[0])
            step=cfg["step_myr"]/(2 if case=="half_step" else 1)
            t,s=integrate(field,ic,T,step)
            s=s[:,:,0]
            fz,fr=rates(t,s)
            skip=round(c["spacing_myr"]/step)
            x,y,z=s[:3,::skip]
            r=np.hypot(x,y)
            u=t[::skip]
            variants=[(case,r)]
            if case=="reference":
                variants.append(("fixed_R_evaluation",np.full_like(r,r.mean())))
            for label,rad in variants:
                results,f,amp=diagnose(c,name,label,u,curvature(field,rad,z),fz,fr,np.ptp(r))
                rows.extend(results)
                lower=results[0]
                if label=="reference":
                    prediction=lower["predicted_myr"]
                    ax.axvline(prediction,color="#843427",lw=1.2,ls=":",label="4fz − fR")
                if label=="half_step":
                    checks[name]["step_change_myr"]=abs(lower["predicted_myr"]-prediction)
                elif label!="fixed_R_evaluation":
                    mask=(f>=1/36)&(f<=1/17)
                    ax.plot(1/f[mask],100*amp[mask],label=label.replace("_"," "),lw=1.2)
        ax.axvspan(26,27,alpha=.14,color="#976e44")
        ax.set(yscale="log",ylim=(.001,10),title=name,xlim=(17,36))
        ax.grid(alpha=.15)
    axes[0,0].legend(fontsize=8)
    fig.supxlabel("Period (Myr)")
    fig.supylabel("Vertical tide amplitude (% of mean)")
    fig.suptitle("Combination frequency test • 4 Gyr in static fields")
    fig.savefig(run.folder/"sidebands.png",dpi=160)
    pd.DataFrame(rows).to_csv(run.folder/"diagnostics.csv",index=False,lineterminator="\n")
    run.finish(checks,inputs)


if __name__=="__main__":
    main()
