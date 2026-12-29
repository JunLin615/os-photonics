"""Synthetic matched pupil, two indistinguishable bows and a phase probe."""
import json
import math
from os_photonics import solve


def trial(n, probe_nm):
    # Equal increments of u=2 r²/w² give equal annular areas.
    w, b = .004, 25.1863e-9
    du = 24/n
    xy, dz, irr, ref = [], [], [], []
    for i in range(n):
        u = (i+.5)*du
        r = w*math.sqrt(u/2)
        for x, y in ((r, 0), (0, r), (-r, 0), (0, -r)):
            xy.append([x, y, 0])
            dz.append([0, 0, -b*(u-1)])
            irr.append(math.exp(-u))
            ref.append(probe_nm*1e-9*(u-1))
    case = dict(task="wavefront", frame="bench", source="synthetic bow",
                wavelength_nm=633, points_m=xy, area_m2=[math.pi*w*w*du/8]*len(xy),
                matched=dict(irradiance_W_m2=irr, reference_opd_m=ref,
                             opd_error_m=[1e-9]*len(xy)))
    results = solve([dict(case, displacement_m=[[0, 0, s*d[2]] for d in dz],
                          incident_z_sign=-1) for s in (1, -1)])
    rows = [r["result"]["matched"] for r in results]
    for s, row in zip((1, -1), rows):
        a = 2*math.pi*(s*2*b-probe_nm*1e-9)/633e-9
        row["absolute_error"] = abs(row["relative_power"]-1/(1+a*a))
    return rows


if __name__ == "__main__":
    for probe in (0, 25):
        coarse = trial(128, probe)
        plus, minus = trial(512, probe)
        for x, y in zip(coarse, (plus, minus)):
            assert y["absolute_error"] < x["absolute_error"]/12
            assert y["absolute_error"] < .0001
        if probe:
            assert plus["power_interval"][0] > minus["power_interval"][1]
        else:
            assert plus["relative_power"] == minus["relative_power"]
            assert plus["amplitude"][1] == -minus["amplitude"][1]
        print(json.dumps(dict(probe_opd_nm=probe, positive=plus, negative=minus)))
