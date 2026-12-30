"""Re-evaluate exported series at held contrast and rotation. #1110 comment 8228972472."""
import json
import numpy as np
from os_photonics.green_stress import series, export
from os_photonics.shell_table import read
from counter_winding import model, BASE, values, difference, CAP, SHIFT


def trial(pair, weights):
    def harmonic(j, weight):
        return lambda r, u: (.003*weight*np.exp(-1j*j*np.deg2rad(17))*(2*r-1)
                             *(r*np.sqrt(1-u*u))**abs(j))

    harmonics = {j: harmonic(j, weight) for j, weight in zip(pair, weights)}
    tables = []
    grids = []
    for i, order in enumerate((10, 12)):
        polar = 22+4*i
        grids.append(dict(order=order, radial=14+2*i, polar=polar, azimuth=2*polar+1))
        expansion = series(**BASE, harmonics=harmonics, order=order, radial=24+4*i,
                           polar=polar, degrees=4, irradiance_W_m2=1000)
        table = export(expansion=expansion, source="synthetic Green response",
                       nominal=1, contrasts=[1, -.5, 1.1])
        tables.append(json.loads(json.dumps(table)))
        assert read(table=table, contrast=.9, angle_deg=0)["status"] == "uncovered"

    for factor, angle in ((1, 0), (-.5, 37), (1.1, -26)):
        scaled = [factor*v*np.exp(-1j*j*np.deg2rad(angle)) for j, v in zip(pair, weights)]
        refs = [model(pair, scaled, grid) for grid in grids]
        pred = [read(table=t, contrast=factor, angle_deg=angle) for t in tables]
        for p in pred:
            for k in ("force_N", "torque_vector_Nm", "power_W", "m"):
                p[k] = np.asarray(p[k])
            p.update(axial_N=p["force_N"][2], torque_Nm=p["torque_vector_Nm"][2])
        d, ref = pred[-1], refs[-1]
        target = np.stack([ref["radiation"][name] for name in ("U_nm", "V_nm")], axis=1)
        field = np.asarray(d["channels_nm"])@np.array([1, 1j])
        error = np.linalg.norm(field-target)/np.linalg.norm(target)
        other = ref["m"] != 1
        total = ref["power_W"][other].sum()
        shift = np.maximum(difference(*pred), difference(*refs))
        resolved = np.all(shift <= SHIFT) and all(abs(x["heat_W"]-x["net_W"]) <= SHIFT[2] for x in refs)
        delta = difference(d, ref)
        signal = np.minimum(abs(values(d)), abs(values(ref)))
        ratio = abs(d["power_W"][other]-ref["power_W"][other]).sum()/total if total > SHIFT[3] else None
        valid = resolved and ratio is not None and np.all(signal > SHIFT[:3])
        passed = (valid and np.all(abs(values(d)-values(ref)) <= .05*abs(values(ref)))
                  and np.all(delta <= CAP) and ratio <= .05 and error <= .05)
        yield dict(pair=pair, weights=[[z.real, z.imag] for z in weights], scale=factor, angle=angle,
                   passed=bool(passed), resolved=bool(valid), error=error, shift=shift.tolist(),
                   delta=delta.tolist(), ratio=ratio, ref=values(ref).tolist(),
                   force_N=d["force_N"].tolist(), torque_Nm=d["torque_vector_Nm"].tolist(),
                   net_W=d["net_W"])
if __name__ == "__main__":
    for pair in ((1, -1), (1, -2), (1, 0), (-1, 0, 1), (-2, 1, 2)):
        options = (((1, .1j), (.5-.5j, 1+.3j), (1.6, .6), (0, 1)) if len(pair) == 2
                   else ((1, .25j, .7), (.5-.5j, 1+.3j, .6)))
        for weights in options:
            for row in trial(pair, weights):
                print(json.dumps(row, allow_nan=False), flush=True)
