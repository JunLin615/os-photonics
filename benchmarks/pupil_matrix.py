"""Contrast interval matrices against sampled Fresnel recursion on constant stacks."""
from itertools import product
from math import sqrt
from os_photonics import solve
from os_photonics.pupil_matrix import enclose

layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15, 1.45]*8]
stack = dict(layers=layers, substrate_n=1.52)
for film, angle, band, scale in [
        (dict(substrate_n=1.5), [54,58], [510,600], [.8,1.2]),
        (dict(substrate_n=1.4, layers=[dict(n=1.2, thickness_nm=1250)]),
         [0,5], [515,527], [.998,1.005]),
        (stack, [47.5,47.9], [530.99,532.155], [1,1])]:
    def nodes(interval):
        a, b = interval
        return sorted({a, a+.31*(b-a), b})
    for p in ("s","p"):
        request = dict(stack=film, polarization=p, angle_deg=angle,
                       wavelength_nm=band, scale_range=scale)
        bounds = [enclose(**request, panels=n) for n in (1,16)]
        rows = [dict(task="film", polarization=p, wavelength_nm=w, angle_deg=a,
                     substrate_n=film["substrate_n"],
                     layers=[dict(n=r["n"], thickness_nm=r["thickness_nm"]*s)
                             for r in film.get("layers",[])])
                for a,w,s in product(nodes(angle),nodes(band),nodes(scale))]
        samples = [row["result"]["T"] for row in solve(rows)]
        print(angle, p, bounds, len(samples), min(samples), max(samples))
        assert all(lo <= min(samples) <= max(samples) <= hi for lo,hi in bounds)
        assert bounds[1][1]-bounds[1][0] < .5

base = dict(polarization="p", angle_deg=[60,65], wavelength_nm=[480,490])
assert enclose(stack=dict(substrate_n=.7), **base) == (0.,1.)
for bad in (dict(substrate_n=1.4, substrate_thickness_nm=4000), dict(substrate_n=[1.5,.1])):
    try:
        enclose(stack=bad, **base)
    except ValueError:
        continue
    raise AssertionError(bad)
