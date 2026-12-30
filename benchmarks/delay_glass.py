"""Wrapped film phase versus the exact Airy derivative. #7 8238176488."""
from fractions import Fraction as F
from itertools import product
from math import cos, tau
import json
from os_photonics import session
from os_photonics.delay_alias import solve


def readings():
    center = 193*10**12
    travel = F(75,100000)/299792458
    with session() as run:
        for index, spacing in product((1.5,1.), (1,10,100)):
            r = ((1.5-index)/(1.5+index))**2
            delay = float(travel)*(1-r*r)/(1+r*r-2*r*cos(2*tau*center*float(travel)))
            offsets = [-100,-50,0,37,50,100]
            freq = [center+j*spacing*10**7 for j in offsets]
            data = run([dict(task="film", wavelength_nm=299792458e9/f, angle_deg=0,
                             incident_n=index, substrate_n=index, polarization="s",
                             layers=[dict(n=1.5,thickness_nm=500000)]) for f in freq])
            phases = [d["result"]["t_phase_rad"]/tau for d in data]
            for held in (False, True):
                ix = [j for j,s in enumerate(offsets) if held or s!=37]
                yield dict(index=index, spacing_GHz=spacing, held=held, airy_s=delay), dict(
                    frequency_Hz=[freq[j] for j in ix], phase_turns=[phases[j] for j in ix],
                    radius_turns=[1e-5]*len(ix), delay_s=[0,1e-11],budget=1000)


def study():
    for meta, data in readings():
        out = solve(**data)
        intervals = [list(map(F,b["delay_s"])) for b in out["branches"]]
        if meta["index"] == 1.5:
            assert any(lo<=F(75,100000)/299792458<=hi for lo,hi in intervals)
        yield dict(**meta,covers=any(lo<=meta["airy_s"]<=hi for lo,hi in intervals),**out)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False))
