"""Compare detector bounds to a crossed half wave and explicit forward basis changes."""
from cmath import exp
from itertools import product
from math import cos, pi, radians, sin
from os_photonics.film_accept import check, readout

s,p = [[1,0],[0,0]],[[0,0],[1,0]]
air = dict(substrate_n=1)
half = dict(axis_deg=[45,45],opd_nm=[300,300])
band = dict(id="cross",angle_deg=0,range_nm=[599,601],polarization=s,analyzer=p,
            quantity="t_analyzed",retarders=[half])
crossed = check(air,limits=[.98,1],**band)
assert crossed["status"]=="pass"
for w in [599,600,601]:
    assert crossed["outer"][0]<=sin(pi*300/w)**2<=crossed["outer"][1]
assert check(air,limits=[.98,1],**dict(band,retarders=[]))["status"]=="fail"

first = dict(axis_deg=[19.9,20.1],opd_nm=[149.5,150.5])
last = dict(axis_deg=[59.9,60.1],opd_nm=[299.5,300.5])
for train in [[first,last],[last,first]]:
    spec = dict(band,retarders=train,analyzer=[[1,0],[0,1]],
                incident_W=.002,responsivity_A_W=[.5,.5])
    result = readout(air,source="synthetic",bins=[spec],limits_A=[0,.001])
    low,high = result["current_A"]
    print(low,high)
    assert high-low<.0001
    for w in band["range_nm"]:
        for setup in product(*(product(t["axis_deg"],t["opd_nm"]) for t in train)):
            x,y = 1,0
            for theta,d in setup:
                c,u = cos(radians(theta)),sin(radians(theta))
                a = (c*x+u*y)*exp(2j*pi*d/w)
                b = -u*x+c*y
                x,y = c*a-u*b,u*a+c*b
            assert low<=.0005*abs(x-1j*y)**2<=high
