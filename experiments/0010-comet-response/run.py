"""First-order vertical tidal torque over one Kepler orbit, with direct checks."""
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from matplotlib import pyplot as plt

from src.records import Run, read_json


def kernel(e, nodes):
    """Gauss-Legendre rule from perihelion to perihelion at 45 degrees in x-z."""
    u, w = np.polynomial.legendre.leggauss(nodes)
    E = np.pi*(u+1)
    elapsed = (E-e*np.sin(E))/(2*np.pi)
    x, y = np.cos(E)-e, np.sqrt(1-e*e)*np.sin(E)
    weights = .5*w*(1-e*np.cos(E))*(x*x-y*y)
    if not np.isclose(weights.sum(), 2.5*e**2, rtol=1e-10, atol=1e-12):
        raise ValueError("Moment check failed")
    return elapsed, weights


def transfer(a, q, periods, nodes):
    """Complex amplitude relative to the static kick, time origin at arrival."""
    e = 1-q/a
    period = a**1.5/1e6
    phase, weights = kernel(e,nodes)
    lags = period*(1-phase)
    response = np.exp(-2j*np.pi*lags/np.asarray(periods)[...,None])
    return (response*weights).sum(axis=-1)/weights.sum()


def direct(a, q, gap, mod, probe, tol=1e-12):
    """Dimensionless x,z in units of a and angular time n t. Polar orbit."""
    e = 1-q/a
    ratio = a**1.5/1e6/(2*np.pi)
    epsilon = (np.pi*ratio/gap)**2
    def rhs(t,y):
        x,z,vx,vz=y
        g=(x*x+z*z)**(-1.5)
        return [vx,vz,-g*x,-g*z-epsilon*(1+mod*np.cos(2*np.pi*ratio*t/probe))*z]
    def peri(t,y):
        return y[0]*y[2]+y[1]*y[3]
    peri.direction=1
    p=(1-e)/np.sqrt(2)
    v=np.sqrt((1+e)/(1-e))/np.sqrt(2)
    sol=solve_ivp(rhs,(0,2.3*np.pi),[p,p,-v,v],method="DOP853",events=peri,
                  rtol=tol,atol=tol*.01,max_step=.05)
    if not sol.success or abs(sol.t_events[0][-1]-2*np.pi)>.5:
        raise ArithmeticError("Missed next perihelion")
    x,z,vx,vz=sol.y_events[0][-1]
    dt=ratio*sol.t_events[0][-1]
    t,w=kernel(e,128)
    linear=-np.pi*epsilon*np.sum(w*(1+mod*np.cos(2*np.pi*ratio*2*np.pi*t/probe)))
    h0=2*p*v
    kick=x*vz-z*vx-h0
    return dict(a_au=a,modulation=mod,next_peri_myr=dt,q_next_au=np.hypot(x,z)*a,
                linear_dh=linear,direct_dh=kick,dh_over_h=kick/h0,
                relative_kick_error=abs((kick-linear)/kick))


def main():
    run=Run("0010-comet-response")
    c=run.config
    gap=c["reference_gap_myr"]
    if abs(gap-read_json(c["reference"])["vertical_gap_myr"])>1e-9:
        raise ValueError("Reference changed")
    q, n = c["q_au"],c["nodes"]
    periods=np.array(c["periods_myr"])
    rows,checks,pops=[],[],[]
    err=0.
    for a in c["a_au"]:
        v=transfer(a,q,periods,n)
        period=a**1.5/1e6
        err=max(err,np.max(abs(v-transfer(a,q,periods,2*n))))
        for p,r,limit in zip(periods,v,transfer(a,0,periods,n)):
            rows.append(dict(a_au=a,orbit_myr=period,probe_myr=p,transmitted=abs(r),phase_rad=np.angle(r),
                             lag_mod_myr=(-np.angle(r)*p/(2*np.pi))%p,
                             elongated_limit=abs(limit),uniform_window=abs(np.sinc(period/p)),
                             tidal_to_solar_at_a=(period/(2*gap))**2))
    for a in c["direct_a_au"]:
        for m in [0,c["modulation"]]:
            row=direct(a,q,gap,m,26.5)
            coarse=direct(a,q,gap,m,26.5,1e-10)
            row["solver_difference_dh"]=abs(coarse["direct_dh"]-row["direct_dh"])
            checks.append(row)
    grid=np.geomspace(min(c["a_au"]),max(c["a_au"]),301)
    # Response normalized by each orbit's static torque. These weights are illustrative.
    phase,w=kernel(1,n)
    for p in periods:
        r=np.sum(np.exp(-2j*np.pi*grid[:,None]**1.5/1e6*(1-phase)/p)*w,axis=1)/w.sum()
        for power in [-1,0,1]:
            weight=(grid/grid[0])**power
            avg=np.trapezoid(weight*r,x=np.log(grid))/np.trapezoid(weight,x=np.log(grid))
            pops.append(dict(period_myr=p,weight_power=power,transmitted=abs(avg),
                             phase_rad=np.angle(avg),lag_mod_myr=-np.angle(avg)*p/(2*np.pi)%p))
    for name,table in [("response",rows),("direct",checks),("mixtures",pops)]:
        pd.DataFrame(table).to_csv(run.folder/(name+".csv"),index=False,lineterminator="\n")
    fig,ax=plt.subplots(1,2,figsize=(10,4.5),layout="constrained")
    for p in [26.5,40,150]:
        angle=-2*np.pi*grid[:,None]**1.5/1e6*(1-phase)/p
        r=np.sum(np.exp(1j*angle)*w,axis=1)/w.sum()
        ax[0].plot(grid/1000,abs(r),label=f"{p:g} Myr")
        ax[1].plot(grid/1000,-np.unwrap(np.angle(r))/(2*np.pi),label=f"{p:g} Myr")
    ax[0].plot(grid/1000,abs(np.sinc(grid**1.5/1e6/26.5)),ls=":",color="gray",label="26.5 Myr uniform")
    ax[0].set(ylabel="Fraction of modulation retained",ylim=(0,1.05))
    ax[1].set(ylabel="Phase lag (cycles)")
    for a in ax:
        a.set_xlabel("Semimajor axis (thousand au)")
        a.grid(alpha=.2)
        a.legend(fontsize=8)
    fig.suptitle("Single-orbit torque response • elongated Kepler orbit limit")
    fig.savefig(run.folder/"transfer.png",dpi=160)
    run.finish(dict(max_quadrature_change=err,
                    max_direct_relative_error=max(k["relative_kick_error"] for k in checks),
                    max_solver_delta=max(k["solver_difference_dh"] for k in checks)),[c["reference"]])


if __name__=="__main__":
    main()
