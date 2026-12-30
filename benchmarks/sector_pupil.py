"""Synthetic azimuthal pilot calibration. Run after installing OS Photonics."""
from itertools import product
from math import radians, sin, sqrt
from os_photonics import solve
from os_photonics.sector_pupil import bounds


def pilot(edge, y, gain=0, bias=0):
    return dict(end_deg=edge, reading=[y, y], gain=[1-gain, 1+gain], offset=[-bias, bias])


def target(edge, w, t):
    return dict(end_deg=edge, incident_W=w, T=t)


def pair(gain=0, bias=0):
    return dict(angle_deg=45, target=[target(180, .5, .005), target(360, .5, .085)],
                pilot=[pilot(180, 1, gain, bias), pilot(360, .7, gain, bias)])


def study(rings, rotation, error=0):
    return bounds(source="synthetic normalized pilot", target_nm=532, pilot_nm=600,
                  rings=rings, rotation_deg=rotation, chromatic_error=error)


for deg in (0, 20, 30, 180):
    r = study([pair()], [-deg, deg])
    lo, hi = r["fraction"]
    assert abs(lo-.03225/.85) < 1e-14
    assert abs(hi-(.03225+.012*deg/180)/.85) < 1e-14
    assert (hi < .04) == (deg < 26.25)
    print("Rotation", deg, lo, hi)

# Increase the error budget one contribution at a time.
for gain, bias, delta in [(0, 0, 0), (.01, 0, 0), (.01, .005, 0), (.01, .005, .01)]:
    r = study([pair(gain, bias)], [-20, 20], delta)
    a = (1-bias)/(1+gain)-delta
    b = (.7+bias)/(1-gain)+delta
    expected = .005+.08*(8*b+a)/(9*(a+b))
    assert abs(r["fraction"][1]-expected) < 1e-14
    assert (r["fraction"][1] > .04) == (delta > 0)
    print("Calibration", gain, bias, delta, r["fraction"])

# Incompatible calibration remains incompatible even with loose chromaticity.
bad = dict(pair(), pilot=[pilot(360, 1.01)])
assert study([bad], [0, 0], 1)["status"] == "incompatible"
dark = dict(pair(), pilot=[pilot(360, 0)])
assert study([dark], [0, 0])["status"] == "dark"
assert study([dark], [0, 0], .1)["dark_possible"]

# Two discrete high-angle rings with local p and s sectors. Compare all
# common integer rotations and all calibration corners on a 1° midpoint grid.
layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15, 1.45]*8]
angles = [40, 50]
films = solve([dict(task="film", wavelength_nm=532, layers=layers, substrate_n=1.52,
                    angle_deg=a, polarization=p) for a in angles for p in ("p", "s")])
rings = []
for i, angle in enumerate(angles):
    p, s = [f["result"]["T"] for f in films[2*i:2*i+2]]
    weight = sin(radians(angle))**3
    edge = [99, 217][i]
    split = [76, 246][i]
    rings.append(dict(angle_deg=angle, target=[target(edge, weight*.7, p),
                                             target(360, weight*.3, s)],
                      pilot=[pilot(split, .63, .02, .01), pilot(360, .85, .02, .01)]))

r = study(rings, [-55, 65], .03)
corners = [[(y-.01)/1.02-.03, (y+.01)/.98+.03] for y in [.63, .85]*2]
def replay(deg, keep):
    w = t = 0.
    for i, ring in enumerate(rings):
        a, b = ring["target"]
        edge = a["end_deg"]
        for j in range(360):
            cell = a if j < edge else b
            width = edge if j < edge else 360-edge
            index = (j+.5-deg) % 360 >= ring["pilot"][0]["end_deg"]
            flux = keep[2*i+index]*cell["incident_W"]/width
            w += flux
            t += flux*cell["T"]
    return t/w


values = [replay(deg, keep) for deg in range(-55, 66) for keep in product(*corners)]
for name, truth in zip(("low", "high"), (min(values), max(values))):
    point = r[name]
    assert abs(point["fraction"]-truth) < 1e-13
    assert abs(replay(point["rotation_deg"], point["keep"])-truth) < 1e-13
    print("Dichroic", name, point)
