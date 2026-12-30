"""Fixed-support heat transfer and held projections. #7 comment 8229155256."""
import json
import numpy as np
from os_photonics.thermal_modes import project, match
from green_thermal_modes import BOX, MODES, optical, point_heat, physics, deposit, K, L, BATH

HELD = [[0, 0, 1], [0, 2, 0], [1, 0, 1], [0, 1, 1], [2, 1, 0], [1, 1, 1]]
ALL = dict(BOX, modes=MODES+HELD)


def trial(pair, weights):
    solutions = [optical(pair, weights, i) for i in (0, 1)]
    for axis, frame in (("z", np.eye(3)), ("x", np.eye(3)[[2, 0, 1]])):
        volumes = [point_heat(out, source="synthetic", axes_bench=frame) for out in solutions]
        low, ref = [project(**ALL, points_m=v["points_m"], power_W=v["power_W"])["projection_K"]
                    for v in volumes]
        b = volumes[1]
        for n in (4, 8, 12):
            source = dict(points_m=b["points_m"], power_W=b["power_W"])
            grid = deposit(**source, shape=[n]*3, spacing_m=[L/n]*3, origin_m=BOX["origin_m"])
            grid.update(k_W_mK=K, faces={"z-": dict(temperature_K=BATH)})
            out = physics(dict(kind="thermal", grid=grid))
            centers = np.asarray(out["grid"]["centers_m"])
            fit = match(**source, **BOX, centers_m=centers, deposited_W=out["power_W"])
            results = {"baseline": out}
            if fit["status"] == "matched":
                grid["generation_W_m3"] = (fit.pop("power_W")/(L/n)**3).tolist()
                results["matched"] = physics(dict(kind="thermal", grid=grid))
            for method, solution in results.items():
                p = np.asarray(solution["power_W"])
                gap = p.sum()-b["total_W"]
                shift = np.linalg.norm(p@centers/p.sum()-b["centroid_m"])
                if abs(gap) > 1e-22 or shift > 1e-18:
                    raise ArithmeticError("lost power or centroid")
                mapped = project(**ALL, points_m=centers, power_W=p)["projection_K"]
                fv = project(**ALL, points_m=centers, power_W=p, shape=[n]*3)
                actual = (np.asarray(solution["temperature_K"])-BATH)@fv["basis"]/len(p)
                for j, mode in enumerate(ALL["modes"]):
                    scale = abs(ref[j])
                    valid = scale > 1e-12 and abs(low[j]-ref[j]) <= .0001*scale
                    errors = dict(mapping=mapped[j]-ref[j], thermal=actual[j]-mapped[j],
                                  total=actual[j]-ref[j], discrete=actual[j]-fv["projection_K"][j])
                    yield dict(pair=pair, weights=[[z.real, z.imag] for z in weights], axis=axis,
                               n=n, method=method, fit=fit, gap_W=gap, shift_m=shift, mode=mode,
                               held=mode in HELD, resolved=bool(valid), reference_K=ref[j],
                               errors_K=errors, optical_K=low[j]-ref[j],
                               passed={k: bool(valid and abs(e) <= .01*scale)
                                       for k, e in errors.items()})


if __name__ == "__main__":
    for pair in ((-1, 0, 1), (-2, 1, 2)):
        for weights in ((1, .25j, .7), (.5-.5j, 1+.3j, .6)):
            for row in trial(pair, weights):
                print(json.dumps(row, allow_nan=False))
