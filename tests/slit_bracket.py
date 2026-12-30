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

# A quadratic matrix trajectory can have zero third derivative despite
# differing axes at all three knots. Encode its exact balanced contrasts.
def changed(z,t):
    return (1+.12j*t*t)*z.real+(.08*t*(1-t)+1j*(1-.04*t))*z.imag


def raw(z,t):
    y = changed(z,t)
    return dict(reference=2,events_per_unit=10**12,saturated=False,
                counts=[[round((3+s*2*v)*1e12) for s in (1,-1)]
                        for v in (y.real,y.imag,-y.real,-y.imag)])


def knot(t):
    return dict(real=raw(1,t),imag=raw(1j,t))


read,report = calibrate(dict(knot(0),middle=knot(.5),end=knot(1),third=0),.0001,"quadratic")
shared = shared_reader(read,report)
for i in range(21):
    t = i/20
    z = .6*exp(2j*t)
    sample = dict(raw(z,t),time=t)
    x,e = read(sample)
    assert abs(x-z)<1e-12 and 0<e<1e-4
    assert abs(shared(sample).z-z)<=shared(sample).radius()

# Independently verify the physical phase drift and cubic remainder.
for mirror in (-1,1):
    axes = dict(basis(0,mirror),middle=basis(.5,mirror),end=basis(1,mirror),third=.0015)
    read,report = calibrate(axes,.0001,"curved")
    for j in range(33):
        t = j/32
        z = .7*exp(4j*t)
        x,e = read(frame(z,t,mirror))
        assert abs(x-z)<=e<1e-4
