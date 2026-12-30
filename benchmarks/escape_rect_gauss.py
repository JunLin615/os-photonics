"""Hold the transverse grid fixed, vary in-plane integration. #7 8238056214."""
from itertools import combinations
import json
import numpy as np
from escape_rect import spectrum, channel, LINES, CASES, metrics
from os_photonics.chord_flux import integrate


def direct(line, panels):
    u,v,_,_,f = spectrum(line, 500000, panels, 192, gauss=True)
    return [integrate(wavelength_nm=line[0], u=u, v=v, amplitudes=f,
                      center_nm=[265000,0], size_nm=[width,32000],
                      angle_rad=np.radians(angle), order=16, panel_nm=4000)
            for width, angle in CASES]


def study():
    grids = {"midpoint": [channel(line,500000,1664,192) for line in LINES]}
    for n in (96,128,160):
        grids[str(n)] = [direct(line,n) for line in LINES]
    for i,(width,angle) in enumerate(CASES):
        readings = {k: metrics([line[i] for line in data]) for k,data in grids.items()}
        def values(row):
            return np.array(row["T"]+[row["signal"], row["share"]])
        gap = max(float(max(abs(values(a)-values(b)))) for a,b in combinations(readings.values(),2))
        last = readings["160"]
        passed = last["share"] <= .08 and last["signal"] >= .70
        yield dict(width_nm=width, angle_deg=angle, readings=readings, gap=gap,
                   status="unresolved" if gap>1e-5 else "within" if passed else "outside")


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False),flush=True)
