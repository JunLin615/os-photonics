"""Recover independent counterpropagating unit modes on a common Cartesian frame."""
from math import cos, sin, pi
from cmath import exp
from os_photonics import solve
from os_photonics.fiber_trace import solve as project
from os_photonics.utilities import guide

case = guide("fiber_trace")["example"]
assert project(**case)["status"] == "projected"
assert project(**dict(case, left="dark"))["status"] == "zero_projection"
assert project(**dict(case, frequency_Hz="135e12"))["status"] == "unavailable_mode"
case["parameters"]["modes"] = ["HE11_y", "HE11_x"]
points, weights = [], []
for panel in range(12):
    for x,w in ((.8611363115940526,.34785484513745385),(.3399810435848563,.6521451548625461)):
        for sign in (-1,1):
            r = 500*(panel+(1+sign*x)/2)
            for j in range(12):
                points.append([r*cos(j*pi/6), r*sin(j*pi/6)])
                weights.append(500*w*r*pi/12)
for side, angle, direction in [("left", 0, 1), ("right", pi/2, -1)]:
    m = solve(dict(task="fiberhe", wavelength_nm=299792458/193000, n_core=1.8, n_clad=1,
                   radius_nm=500, points_nm=points, polarization_rad=angle))["result"]
    samples = [dict(point_nm=p, weight_nm2=w, E_V_m=f["E_V_m"],
                    H_A_m=[[direction*a,direction*b] for a,b in f["H_A_m"]])
               for p,w,f in zip(points, weights, m["fields"])]
    case[side] = dict(source="synthetic mode", samples=samples)
result = project(**case)
t = exp(1j*m["beta_rad_per_nm"]*10000)
out = result["receiver"]["lines"][0]["outgoing"]
assert max(abs(complex(*a)-b) for a,b in zip(out, [t,0,0,t])) < 2e-4, out
