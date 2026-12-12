"""Matched curvature and matched column of vertical restoring force gradient."""
from importlib import import_module

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt

from src.orbit import SmoothField, solar_draws, integrate, invariants
from src.galactic import logcosh
from src.tides import projection
from src.records import Run, read_json

rates = import_module("experiments.0011-sideband.run").rates


class Profiles(SmoothField):
    def __init__(self,cfg,draws):
        super().__init__(cfg,draws)
        self.L=draws.L_pc.to_numpy()/1000
        self.exp=(draws.profile=="exp").to_numpy()

    def weight(self,r):
        return self.nu2*np.exp(-(r-self.r0)/self.rd)

    def vertical(self,r,z):
        u=abs(z)/self.L
        return self.weight(r)*self.L**2*np.where(self.exp,u+np.expm1(-u),logcosh(u))

    def gradient(self,r,z):
        g=(self.b+self.a*r)**2/r-self.vertical(r,z)/self.rd
        u=z/self.L
        h=self.weight(r)*self.L*np.where(self.exp,-np.sign(u)*np.expm1(-abs(u)),np.tanh(u))
        return g,h


def fourier_check(ratio):
    theta=2*np.pi*np.arange(65536)/65536
    u=ratio*np.sin(theta)
    return dict(ratio=ratio,exp=2*np.mean(np.exp(-abs(u))*np.cos(4*theta)),
                leading_exp=4*ratio/(15*np.pi),smooth=2*np.mean(np.cos(4*theta)/np.cosh(u)**2),
                leading_smooth=ratio**4/12)


def simulate(c,cfg,step):
    draws=solar_draws(cfg).iloc[:1]
    grid=pd.DataFrame([(L,kind) for L in c["L_pc"] for kind in ["smooth","exp"]],
                      columns=["L_pc","profile"])
    for k in draws.columns:
        grid[k]=draws[k].iat[0]
    field=Profiles(cfg,grid)
    t,s=integrate(field,grid,c["duration_myr"],step)
    rows=[]
    stride=round(1/step)
    for i,row in grid.iterrows():
        fz,fr=rates(t,s[:,:,i])
        x,y,z=s[:3,::stride,i]
        r=np.hypot(x,y)
        u=z/(row.L_pc/1000)
        weight=field.nu2[i]*np.exp(-(r-field.r0)/field.rd)
        for profile,k in [("exp",np.exp(-abs(u))),("smooth",np.cosh(u)**-2)]:
            y=weight*k
            record=dict(L_pc=row.L_pc,force=row.profile,readout=profile,zmax_pc=1000*max(abs(z)),
                        vertical_myr=1/fz,radial_myr=1/fr,lower_myr=1/(4*fz-fr))
            for label,f in [("second",2*fz),("fourth",4*fz),("lower",4*fz-fr),("upper",4*fz+fr)]:
                record[label]=abs(projection(t[::stride],y,1/f))
            rows.append(record)
    return pd.DataFrame(rows),invariants(field,s)


def main():
    run=Run("0012-profile")
    c=run.config
    cfg=read_json(c["orbits"])
    d,checks=simulate(c,cfg,cfg["step_myr"])
    fine,_=simulate(c,cfg,cfg["step_myr"]/2)
    d["refinement_change"]=abs(d.lower-fine.lower)
    checks["largest_change"]=d.refinement_change.max()
    checks["max_period_change_myr"]=abs(d.lower_myr-fine.lower_myr).max()
    check=pd.read_csv(c["benchmark"]).query("model=='Smooth' and case=='reference' and radial_order==-1").iloc[0]
    actual=d.query("L_pc==400 and force=='smooth' and readout=='smooth'").iloc[0]
    np.testing.assert_allclose([actual.lower_myr,actual.lower],[check.predicted_myr,check.fraction],rtol=1e-6)
    d.to_csv(run.folder/"profiles.csv",index=False,lineterminator="\n")
    fo=pd.DataFrame([fourier_check(a) for a in c["A_over_L"]])
    fo.to_csv(run.folder/"fourier.csv",index=False,lineterminator="\n")
    fig,axes=plt.subplots(1,2,figsize=(10,4.5),layout="constrained")
    for tag,color,name in [("exp","#b24e26","Exponential"),("smooth","#235c81","sech²")]:
        for readout in ["exp","smooth"]:
            data=d[(d.force==tag)&(d.readout==readout)]
            axes[0].plot(data.L_pc,100*data.lower,"o-" if tag==readout else ":",
                         color=color,label=name+(" dynamics" if tag==readout else " • exchanged curvature"))
        data=d[(d.force==tag)&(d.readout==tag)]
        axes[1].plot(data.L_pc,data.lower_myr,"o-",color=color,label=name)
    axes[0].set(yscale="log",ylabel="Sideband amplitude (% of mean)")
    axes[1].set(ylabel="Combination period (Myr)")
    axes[1].axhspan(26,27,alpha=.12,color="grey")
    for ax in axes:
        ax.set_xlabel("Matched vertical length L (pc)")
        ax.legend(fontsize=7)
        ax.grid(alpha=.15)
    fig.suptitle("Changing the shape of the vertical restoring force • 4fz − fR")
    fig.savefig(run.folder/"profile.png",dpi=150)
    run.finish(checks,[c["orbits"],c["benchmark"],"experiments/0011-sideband/run.py"])


if __name__=="__main__":
    main()
