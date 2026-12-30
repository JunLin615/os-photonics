"""Continuous high-angle dichroic versus an independent matrix and area integral."""
from math import cos, pi, sin, sqrt
from os_photonics.pupil_film import bounds

layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15, 1.45]*8]
cell = dict(u=[.62, .78], v=[-.04, .04])
request = dict(source="synthetic air pupil", target_nm=532, pilot_nm=600,
               target=[dict(cell, polarization="p", incident_W=1)],
               pilot=[dict(cell, reading=[.5, .5], gain=[1, 1], offset=[0, 0])],
               stack=dict(layers=layers, substrate_n=1.52), shift_u=[-.003, .003],
               shift_v=[-.001, .001], chromatic_error=0)


def matrix(u, v):
    # Local p admittances, with exit and entrance flux normalization.
    h = u*u+v*v
    y = 1/sqrt(1-h)
    z = 1.52**2/sqrt(1.52**2-h)
    a, b, c, d = 1, 0, 0, 1
    for layer in layers:
        n = layer["n"]
        kz = sqrt(n*n-h)
        eta = n*n/kz
        phase = 2*pi*kz*layer["thickness_nm"]/532
        x, t = cos(phase), 1j*sin(phase)
        a, b, c, d = a*x+b*t*eta, a*t/eta+b*x, c*x+d*t*eta, c*t/eta+d*x
    return 4*y*z/abs(a*y+b*y*z+c+d*z)**2


print("Representative angle", matrix(.7, 0))
assert matrix(.7, 0) < .04
for n, panels in [(1, 2), (8, 2), (8, 4)]:
    r = bounds(**request, tiles=[n, 1], angle_panels=16, panels=panels)
    print("Pupil", n, panels, r["fraction"], r["low"]["fraction_range"], r["high"]["fraction_range"])
    if n == 1:
        assert r["low"]["fraction_range"][1] > .04 > r["high"]["fraction_range"][0]
    else:
        assert r["low"]["fraction_range"][1] < .04 < r["high"]["fraction_range"][0]


def replay(name):
    point = r[name]
    # Sample every 0.001 direction cosine. The maximizing and minimizing
    # shifts on this case put all boundaries exactly on sample edges.
    dx, dy = [round(1000*x) for x in point["shift"]]
    assert [dx/1000, dy/1000] == point["shift"]
    pixel = dict(point["keep"][0])
    free = dict(pair for group in point["keep"][1:] for pair in group)
    retained = transmitted = pilot = 0.
    for i in range(620, 780):
        index = (i-620)//20
        for j in range(-40, 40):
            inside = 620 <= i-dx < 780 and -40 <= j-dy < 40
            m = pixel[index] if inside else free[index]
            t = matrix((i+.5)/1000, (j+.5)/1000)
            lo, hi = r["rows"][index]["T"]
            assert lo <= t <= hi
            retained += m
            transmitted += t*m
            if inside:
                pilot += m
    pilot += (12800-(160-abs(dx))*(80-abs(dy)))*pixel.get(-1, 0)
    assert abs(pilot/12800-.5) < 1e-12
    assert abs(retained/12800-point["retained"]) < 1e-12
    value = transmitted/retained
    lo, hi = point["fraction_range"]
    assert r["fraction"][0] <= lo <= value <= hi <= r["fraction"][1]
    print("Replayed", name, point["shift"], value)


replay("low")
replay("high")

# Edge checks. The origin is inside the tile and the p/s distinction
# vanishes at zero angle. A unity interface may leave the ceiling test
# unresolved, but its full interval must still contain unit power.
center = dict(u=[-.1, .1], v=[-.2, .2], polarization="s", incident_W=1)
control = bounds(**dict(request, stack=dict(substrate_n=1), target=[center]),
                 angle_panels=1, panels=1)
assert control["rows"][0]["angle_deg"][0] == 0
assert control["fraction"][1] == 1 and control["fraction"][0] > .99999
