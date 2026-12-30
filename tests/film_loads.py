"""Independent plane-film amplitudes and covariance check, without OS Physics."""
from cmath import exp, sqrt
from math import cos, dist, pi, radians, sin
from os_photonics import session
from os_photonics.film_loads import film_loads

patch = dict(point_m=[.01, 0, 0], normal=[0, 1, 0], tangent=[0, 0, 1],
             front_W=3, rear_W=2, gamma=[.4, -.5], polarization="p",
             angle_deg=-47, wavelength_nm=610, layers=[dict(n=[1.8, .15], thickness_nm=72)])
with session() as run:
    for pol in ("s", "p"):
        x = dict(patch, polarization=pol)
        result = film_loads(source="synthetic", patches=[x], run=run)
        # Geometric sum over round trips. Fixed tangential electric basis.
        theta = radians(x["angle_deg"])
        n = 1.8+.15j
        q = sqrt(n*n-sin(theta)**2)
        y = q/cos(theta) if pol == "s" else n*n*cos(theta)/q
        z = exp(2j*pi*q*72/610)
        a = (1-y)/(1+y)
        r = a*(1-z*z)/(1-a*a*z*z)
        t = (1-a*a)*z/(1-a*a*z*z)
        def port(u, v):
            return 3*abs(u)**2+2*abs(v)**2+2*(sqrt(6)*(.4-.5j)*u.conjugate()*v).real
        left, right = port(r, t), port(t, r)
        heat = 5-left-right
        expected = [0, cos(theta)*(-1-left+right)/299792458, sin(theta)*heat/299792458]
        assert abs(result["heat"]["total_W"]-heat) < 1e-12
        assert dist(result["samples"][0]["outgoing_W"], [left, right]) < 1e-12
        assert dist(result["force"]["forces_N"][0], expected) < 1e-21
    for change in (dict(gamma=[1, .1]), dict(tangent=[0, 1, 0]), dict(rear_W=-2),
                   dict(point_m=[0, 0, float("inf")]), dict(normal=[0, 2, 0])):
        try:
            film_loads(source="synthetic", patches=[dict(patch, **change)], run=run)
        except ValueError:
            continue
        raise AssertionError(change)
