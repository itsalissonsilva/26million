"""Differential gravitational acceleration in an inertial Galactocentric basis."""
import numpy as np

from src.orbit import C


class Bar:
    """Exterior rotating quadrupole. Lookback t reverses the pattern's advance."""
    def __init__(self, cfg):
        self.omega = cfg["speed"]
        self.angle = np.deg2rad(cfg["angle_deg"])
        self.A = .5*cfg["epsilon"]*cfg["vc"]**2*cfg["R0"]**3

    def parts(self, p, t):
        x,y,z = p
        if np.min(np.hypot(x,y)) < 5:
            raise ValueError("Exterior approximation invalid below 5 kpc")
        angle = 2*(self.angle-self.omega*C*t)
        c,s = np.cos(angle),np.sin(angle)
        mp = np.array([c*x+s*y,s*x-c*y,0*z])
        return np.sum(p*p,axis=0), np.sum(p*mp,axis=0), mp, c, s

    def value(self,p,t):
        r2,q,*_ = self.parts(p,t)
        return -self.A*q*r2**(-2.5)

    def __call__(self,p,t):
        r2,q,mp,_,_ = self.parts(p,t)
        return C**2*self.A*r2**(-2.5)*(2*mp-5*q*p/r2)

    def tensor(self,p,t):
        r2,q,mp,c,s = self.parts(p,t)
        M = [[c,s,0],[s,-c,0],[0,0,0]]
        return C**2*self.A*r2**(-2.5)*np.array([
            [2*M[i][j] - 10*(mp[i]*p[j]+mp[j]*p[i])/r2 - 5*q*(i==j)/r2
             + 35*q*p[i]*p[j]/r2**2 for j in range(3)] for i in range(3)])


def tide(field,p):
    x,y,z=p
    r = np.hypot(x,y)
    c,s = x/r,y/r
    rr,tt,zz,rz=field.hessian(r,z)
    xy=(rr-tt)*c*s
    return -C**2*np.array([[rr*c*c+tt*s*s,xy,rz*c],
                           [xy,rr*s*s+tt*c*c,rz*s],
                           [rz*c,rz*s,zz]])


def weighted(x):
    """Hann-weighted demeaned series, shape (time, ...)."""
    x=np.asarray(x)
    w=np.hanning(len(x)).reshape((-1,)+(1,)*(x.ndim-1))
    w=w/w.sum(axis=0)
    mean=np.sum(w*x,axis=0)
    if np.any(abs(mean)<1e-12):
        raise ValueError("Relative amplitude undefined")
    return 2*w*(x-mean)/abs(mean)


def projection(t, x, period):
    shape=(-1,)+(1,)*(x.ndim-1)
    return np.sum(weighted(x)*np.exp(-2j*np.pi*t/period).reshape(shape),axis=0)


def spectrum(t,x,c):
    low,high=c["period_bounds"]
    freq=np.fft.rfftfreq(c["nfft"],t[1]-t[0])
    mask=(freq>=1/high)&(freq<=1/low)
    return 1/freq[mask],np.abs(np.fft.rfft(weighted(x),c["nfft"])[mask])
