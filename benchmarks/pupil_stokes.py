"""Two high-NA lobes with common source polarization and a scalar mask."""
from math import cos, sin, sqrt, pi
from os_photonics.pupil_stokes import SharedMonitor, _p_fraction, _vertices

layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15, 1.45]*8]
a, b = [.73, .75], [-.01, .01]
design = dict(source="synthetic two lobes", target_nm=532, pilot_nm=600,
              stack=dict(layers=layers, substrate_n=1.52), limit=.04,
              target=[dict(u=a, v=b, incident_W=.5), dict(u=b, v=a, incident_W=.5)],
              tiles=[4, 4], angle_panels=16)
monitor = SharedMonitor(**design)
codes = monitor.recipe()["codes"]
assert list(codes) == ["negative"]
pattern = codes["negative"]
assert sum(pattern[:16]) == sum(pattern[16:])


def study(y, dx=.0001, dy=.0001, **kwargs):
    reading = dict(reading=[y-.003, y+.003], gain=[.995, 1.005], offset=[-.002, .002])
    return monitor.assess(readings=dict(negative=reading), calibration_source="synthetic",
                          weight_error=1/510, chromatic_error=.005,
                          shift_u=[-dx, dx], shift_v=[-dy, dy], **kwargs)


for dx, dy in [(.0001, .0001), (.003, .001)]:
    full = study(.95, dx, dy)
    half = study(.5, dx, dy, Q=[1, 1], U=[0, 0])
    balanced = study(.5, dx, dy, Q=[-.1, .1])
    print("Registration", dx, dy, full["residual_W"], full["independent_W"],
          half["residual_W"], balanced["residual_W"])
    finer = study(.95, dx, dy, tangents=8)
    print("Eight tangents", finer["residual_W"])
    assert finer["status"] == full["status"]
    assert full["status"] == ("below" if dx == .0001 else "unresolved")
    assert full["independent_W"][1] > 0
    assert half["status"] == "unresolved" and balanced["status"] == "below"
assert study(.5, Q=[.8, .9], U=[.8, .9])["status"] == "incompatible"
assert len(_vertices([-1, 1], [-1, 1], 0, 4)) == 1
assert len(_vertices([.8, .8], [.6, .6], 1, 4)) == 1


def transport(u, v, x, y):
    # Explicit 3-D Rodrigues rotation of the source Jones vector.
    r = sqrt(u*u+v*v)
    z = sqrt(1-r*r)
    axis = (-v/r, u/r, 0)
    field = (x, y, 0)
    dot = sum(k*e for k, e in zip(axis, field))
    out = [z*e+(1-z)*dot*k+r*(axis[i-2]*field[i-1]-axis[i-1]*field[i-2])
           for i, (e, k) in enumerate(zip(field, axis))]
    assert abs(sum(k*e for k, e in zip((u, v, z), out))) < 1e-13
    p = (z*u/r, z*v/r, -r)
    return abs(sum(k*e for k, e in zip(p, out)))**2


def matrix(h, pol):
    def adm(n):
        q = sqrt(n*n-h)
        return q if pol == "s" else n*n/q
    a0, b0, c0, d0 = 1, 0, 0, 1
    for layer in layers:
        n = layer["n"]
        y = adm(n)
        phase = 2*pi*layer["thickness_nm"]*sqrt(n*n-h)/532
        x, z = cos(phase), sin(phase)
        a0, b0, c0, d0 = (a0*x-b0*z*y, a0*z/y+b0*x, c0*x+d0*z*y, d0*x-c0*z/y)
    air, glass = adm(1), adm(1.52)
    return 4*air*glass/((air*a0+glass*d0)**2+(c0+air*glass*b0)**2)


def replay(n):
    result = []
    for cell in design["target"]:
        total = 0.
        for i in range(n):
            for j in range(n):
                u, v = [cell[k][0]+.02*(l+.5)/n for k, l in (("u", i), ("v", j))]
                p = transport(u, v, 1, 0)
                h = u*u+v*v
                total += p*matrix(h, "p")+(1-p)*matrix(h, "s")
        result.append(.5*(total/(n*n)-.04))
    return result


# The unknown mask may pass just one whole lobe. For these known
# alternatives use zero shift and ideal electronics within the boxes.

for n in (16, 32):
    direct = replay(n)
    print("Single lobes", n, direct)
    for i, value in enumerate(direct):
        means = [int(j//16 == i) for j in range(32)]
        lower, upper = monitor.known_mask(Q=1, U=0, keep=means)["residual_W"]
        assert lower <= value <= upper
        assert (lower > 0 if i == 0 else upper < 0)
        if n == 32:
            print("Known aperture", i, float(lower), float(upper))


# Corner wrap at negative u, a stationary azimuth, and a tile
# containing the origin. Use a nonzero relative Jones phase.
x, y = sqrt(.6), .4+1j*sqrt(.24)
for rect in [(-.7, -.4, -.1, .2), (.35, .7, .1, .35), (-.2, .2, -.2, .2)]:
    lo, hi = _p_fraction(rect, abs(x)**2-abs(y)**2, 2*(x*y.conjugate()).real)
    for i in range(11):
        for j in range(11):
            u = rect[0]+(rect[1]-rect[0])*i/10
            v = rect[2]+(rect[3]-rect[2])*j/10
            if u or v:
                assert lo <= transport(u, v, x, y) <= hi
