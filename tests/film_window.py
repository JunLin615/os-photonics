"""Single slab reference independent of the two-port numerical path."""
from cmath import exp, sqrt
from math import cos, pi, radians, sin
from os_photonics import session
from os_photonics.film_window import film_window

patch = dict(layers=[dict(n=[2, .3], thickness_nm=20)], wavelength_nm=600,
             angle_deg=30, polarization="s", normal=[0, 0, -1], tangent=[1, 0, 0],
             front_W=1, rear_W=1, point_m=[.001, 0, 0])

# Symmetric slab, equal powers. Heat depends only on x=Re gamma,
# and axial moment about y depends only on y=Im gamma.
theta = radians(30)
q = sqrt((2+.3j)**2-sin(theta)**2)
z = exp(2j*pi*q*20/600)
a = (cos(theta)-q)/(cos(theta)+q)
r = a*(1-z*z)/(1-a*a*z*z)
t = (1-a*a)*z/(1-a*a*z*z)
h0 = 2*(1-abs(r)**2-abs(t)**2)
hx = -4*(r.conjugate()*t).real
my = .001*cos(theta)*4*(r.conjugate()*t).imag/299792458
assert hx > 0 and my < 0

with session() as run:
    case = dict(source="synthetic", axis=[0, 1, 0], origin_m=[0]*3, patches=[patch],
                degree=[.75, 1], phase_deg=[-150, 150], heat_W=[.48, .52], run=run)
    def check(**options):
        return film_window(**dict(case, **options))
    x0, x1 = [(v-h0)/hx for v in case["heat_W"]]
    worst = my*(1-x0*x0)**.5
    nearest = -my*(.75**2-x1*x1)**.5
    out = check()
    assert out["status"] == "computed"
    assert abs(out["minimum"]["moment_Nm"]-worst) < 1e-24
    assert abs(out["maximum"]["moment_Nm"]+worst) < 1e-24
    assert abs(abs(out["nearest_zero"]["moment_Nm"])-nearest) < 1e-24
    # With no lower radius, zero occurs inside a clipped chord.
    assert abs(check(degree=[0, 1])["nearest_zero"]["moment_Nm"]) < 1e-24
    # Limit phase to one ray. Both endpoints are on the radial segment.
    edge = check(degree=[0, 1], phase_deg=[45, 45])
    assert abs(edge["minimum"]["moment_Nm"]-my*x1) < 1e-24
    assert abs(edge["maximum"]["moment_Nm"]-my*x0) < 1e-24
    # A wrapped sector with a fixed local phase offset.
    wrapped = check(heat_W=None, phase_deg=[320, 400],
                    patches=[dict(patch, phase_offset_deg=90)])
    assert abs(wrapped["minimum"]["moment_Nm"]-my) < 1e-24
    assert abs(wrapped["maximum"]["moment_Nm"]-.75*my*cos(radians(40))) < 1e-24
    assert check(heat_W=[.9, 1])["status"] == "incompatible"
    assert check(phase_deg=[-10, 10])["status"] == "incompatible"
    # Zero heat is attainable for a lossless stack throughout the sector.
    clear = check(patches=[dict(patch, layers=[])], heat_W=[0, 0])
    assert clear["status"] == "computed"
    for options in (dict(degree=[1, 0]), dict(phase_deg=[0, 361]), dict(heat_W=[-1, 1]),
                    dict(axis=[0, 2, 0]), dict(patches=[dict(patch, gamma=[1, 0])])):
        try:
            check(**options)
        except ValueError:
            continue
        raise AssertionError(options)
