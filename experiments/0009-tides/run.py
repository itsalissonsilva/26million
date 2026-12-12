"""Measure gravitational tidal forcing, without inferring any impact rate."""
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt

from src.orbit import C, GalacticField, integrate, solar_draws, summarize
from src.records import Run, read_json
from src.tides import Bar, tide, projection, spectrum


def trajectory(field, draws, c, cfg, bar=None, refine=1):
    step = cfg["step_myr"]/refine
    t,s = integrate(field,draws,1000,step,bar)
    stride = round(c["spacing_myr"]/step)
    pos = s[:3,::stride,0]
    times = t[::stride]
    T = tide(field,pos)
    if bar:
        T += bar.tensor(pos,times)
    return t,s,times,T


def main():
    run = Run("0009-tides")
    c = run.config
    cfg = read_json(c["orbits"])
    draws = solar_draws(cfg)
    fixed = c["probe_myr"]
    bar = Bar(c["bar"])
    inputs = [c["orbits"]]
    rows, combos, spectra, series, samples, metrics = [],[],[],[],[],{}
    fig, axes = plt.subplots(3,1,figsize=(10,8),sharex=True,layout="constrained")
    for ax,name in zip(axes,cfg["fields"]):
        field = GalacticField(name)
        inputs.extend([field.path,field.path.with_suffix(".json")])
        print(name,flush=True)
        metrics[name]={}
        for kind, perturb in [("static",None),("bar",bar)]:
            d = draws.iloc[:1] if perturb else draws
            t,s,u,T = trajectory(field,d,c,cfg,perturb)
            step = round(c["spacing_myr"]/cfg["step_myr"])
            pos = s[:3,::step,0]
            r = np.hypot(pos[0],pos[1])
            if perturb:
                vx,vy,vz = s[3:,::step,0]/C
                J = (.5*(vx**2+vy**2+vz**2)+field.value(r,pos[2])+bar.value(pos,u)
                     +bar.omega*(pos[0]*vy-pos[1]*vx))
                metrics[name]["bar_jacobi_error"]=np.max(abs(J-J[0]))/c["bar"]["vc"]**2
            else:
                x,y,z = s[:3,::step,1:]
                zz = field.s.ev(np.hypot(x,y),abs(z),dy=2)*C**2
                a = projection(u,zz,fixed)
                samples.append(pd.DataFrame(dict(model=name,draw=np.arange(1,len(a)+1),
                                                  amplitude=abs(a),phase_rad=np.angle(a))))
                metrics[name]["fixed_fraction_05_50_95"]=np.quantile(abs(a),[.05,.5,.95]).tolist()
                metrics[name]["phase_R"]=abs(np.mean(np.exp(1j*np.angle(a))))
            data = {"model":name,"case":kind,"lookback_myr":u}
            for i in range(3):
                for j in range(i,3):
                    data["T"+"xyz"[i]+"xyz"[j]]=T[i,j]
            series.append(pd.DataFrame(data))
            orbit = summarize(t,s[:,:,:1],1000,cfg["comparison_myr"])[0].iloc[0]
            fz,fr = 1/orbit.vertical_myr,1/orbit.radial_myr
            x = -T[2,2]
            for a,b in [(0,1),(2,0),(4,0),(2,-2),(2,-1),(2,1),(2,2)]:
                p = 1/abs(a*fz+b*fr)
                combos.append(dict(model=name,case=kind,nz=a,nr=b,period_myr=p,
                                   fraction=abs(projection(u,x,p))))
            # The two half windows share one endpoint, where the taper vanishes.
            for component,signal in [("vertical",x),("trace",-np.trace(T,axis1=0,axis2=1))]:
                pieces=[]
                for lo,hi in [(0,500),(500,1000),(0,1000)]:
                    keep = (u>=lo)&(u<=hi)
                    tx,y = u[keep],signal[keep]
                    period,amp = spectrum(tx,y,c)
                    val = projection(tx,y,fixed)
                    pieces.append(val)
                    m = amp.argmax()
                    row = dict(model=name,case=kind,component=component,lo=lo,hi=hi,
                               gap_myr=orbit.gap,mean_myr2=y.mean(),peak_myr=period[m],peak_fraction=amp[m],
                               fixed_fraction=abs(val),fixed_phase_rad=np.angle(val))
                    if hi-lo==1000:
                        row["half_shift_cycles"]=np.angle(pieces[1]*pieces[0].conjugate())/(2*np.pi)
                        spectra.append(pd.DataFrame(dict(model=name,case=kind,component=component,
                                                         period_myr=period,fraction=amp)))
                        if component=="vertical":
                            # Differential acceleration along z divided by solar gravity for a radial z separation.
                            row["tidal_to_solar"]=y.mean()*(c["separation_au"]**1.5/1e6/(2*np.pi))**2
                            ax.plot(period,100*amp,label=kind,lw=1.35)
                    rows.append(row)
            target = projection(u,x,fixed)
            for label,f,fac in [("half_step",field,2),("coarse_grid",GalacticField(name,2),1)]:
                _,_,times,tensor = trajectory(f,draws.iloc[:1],c,cfg,perturb,fac)
                metrics[name][kind+"_"+label+"_complex_error"]=abs(target-projection(times,-tensor[2,2],fixed))
        ax.axvspan(26,27,color="#9c603d",alpha=.23)
        ax.set(xscale="log",yscale="log",xlim=(10,250),ylim=(.005,100),
               title=name,ylabel="Amplitude (%)")
        ax.legend(fontsize=8,ncol=2)
        ax.grid(alpha=.2)
    axes[-1].set_xlabel("Period (Myr) • shaded interval 26–27 Myr")
    fig.suptitle("Vertical tidal compression • fraction of mean • 1 Gyr diagnostic",fontsize=14)
    fig.savefig(run.folder/"forcing.png",dpi=155)
    for file,df in [("windows",pd.DataFrame(rows)),("combinations",pd.DataFrame(combos)),
                    ("spectra",pd.concat(spectra)),("tensor",pd.concat(series)),
                    ("ensemble",pd.concat(samples))]:
        df.to_csv(run.folder/(file+".csv"),index=False,float_format="%.11g",lineterminator="\n")
    run.finish(metrics,inputs)


if __name__=="__main__":
    main()
