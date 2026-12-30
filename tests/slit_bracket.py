"""Bracket changing quadratures, including reflection and an unsafe midpoint."""
from cmath import exp
from os_photonics.slit_axes import calibrate,shared_reader,_Transfer


def frame(z,t,mirror,*,endpoint=False):
    steps = [0,1.5,3.18,4.67]
    phase = .035*t+.003*t*(1-t)
    counts = [[round(1e12*abs(z+s*2*exp(1j*(a*mirror+phase)))**2/2)
               for s in (1,-1)] for a in steps]
    out = dict(reference=2,events_per_unit=10**12,counts=counts,saturated=False)
    return out if endpoint else dict(out,time=t)


def basis(t,mirror):
    return dict(real=frame(1,t,mirror,endpoint=True),imag=frame(1j,t,mirror,endpoint=True))


for mirror in (1,-1):
    axes = dict(basis(0,mirror),end=basis(1,mirror),curvature=.012)
    read,report = calibrate(axes,.0001,"synthetic bracket")
    share = shared_reader(read,report)
    full = _Transfer(0j)
    truth = 0j
    for i in range(41):
        t = i/40
        z = (.7+.2*t)*exp(3j*t)
        f = frame(z,t,mirror)
        x,e = read(f)
        assert abs(x-z)<=e<.002
        assert abs(share(f).z-z)<=share(f).radius()
        w = exp(5j*t)
        full = full+share(f).scale(w)
        truth += w*z
    assert abs(full.z-truth)<=full.radius()
    for bad in (-.1,1.001,None):
        try:
            read(dict(f,time=bad))
        except ValueError:
            continue
        raise AssertionError("accepted time outside bracket")
    assert calibrate(dict(axes,end=basis(1,-mirror)),.0001,"singular")[0] is None
    assert calibrate(dict(axes,curvature=10),.0001,"unbounded")[0] is None
