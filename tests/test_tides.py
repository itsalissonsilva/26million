import numpy as np
import pytest
from src.tides import Bar, projection, tide
from src.orbit import C, GalacticField
from src.records import read_json


def test_complex_amplitude_and_convention():
    t=np.arange(1001.)
    x=3+.3*np.cos(2*np.pi*t/25+.37)
    a=projection(t,x,25.)
    assert abs(a)==pytest.approx(.1)
    assert np.angle(a)==pytest.approx(.37)
    assert abs(projection(t,np.ones(len(t)),25.))<1e-12


def test_bar_and_static_tensor():
    b=Bar(read_json("configs/0009-tides.json")["bar"])
    p=np.array([8.1,1.3,.05])
    f=GalacticField("MWPotential2014")
    eps=.00001
    def accel(p):
        x,y,z=p
        r=np.hypot(x,y)
        g,h=f.gradient(r,z)
        return -C**2*np.array([x*g/r,y*g/r,h])
    for func,expected in [(lambda p:b(p,70),b.tensor(p,70)),(accel,tide(f,p))]:
        num=np.array([(func(p+d)-func(p-d))/(2*eps) for d in eps*np.eye(3)]).T
        np.testing.assert_allclose(num,expected,rtol=1e-5,atol=1e-11)
        np.testing.assert_allclose(expected,expected.T,atol=1e-12)
    assert abs(np.trace(b.tensor(p,70)))<1e-14
    grad=np.array([(b.value(p+d,70)-b.value(p-d,70))/(2*eps) for d in eps*np.eye(3)])
    np.testing.assert_allclose(-C**2*grad,b(p,70),rtol=1e-6)
