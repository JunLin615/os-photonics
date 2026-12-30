"""Thermal ambiguity on inscribed cubes. #7 registration 8230636176."""
import json
import numpy as np
from heat_support import (BOX, NEW, optical, point_heat, deposit, physics, K, L, BATH,
                          project, match)
from heat_slab import layers, SLABS
from shell_heat import R
from os_photonics.thermal_modes import inscribe, envelope, _matrix
from os_photonics.thermal_slab import _mean_min


def observe(points_m, power_W, widths_m=None):
    v = project(**dict(BOX, modes=NEW), points_m=points_m, power_W=power_W, widths_m=widths_m)
    slab = layers(points_m, power_W, 0. if widths_m is None else widths_m[:, 2])["rise_K"]
    return np.r_[slab[0]-slab[2], v["projection_K"]]


def columns(centers_m, widths_m, deposited_W):
    total = deposited_W.sum()
    v = project(**dict(BOX, modes=NEW), points_m=centers_m, power_W=deposited_W,
                widths_m=widths_m)
    modes = v["basis"].T/(K*L**3*v["eigenvalue_m2_inv"][:, None])
    z = centers_m[:, 2]+L/2
    height = 0. if widths_m is None else widths_m[:, 2]
    a, b = [_mean_min(z, height, *band) for band in SLABS[[0, 2]]*L]
    return total*np.vstack([(a-b)/(K*L**2), modes])


def trial(source, target, truth, valid):
    args = dict(**source, **BOX, **target)
    fit = match(**args)
    weights = source["power_W"]
    fit["training"] = (_matrix(source["points_m"], weights, BOX)@(weights/weights.sum())).tolist()
    fit["total_W"] = weights.sum()
    power = fit.pop("power_W", None)
    if power is None:
        return fit
    obs = columns(**target)

    def record(p):
        values = observe(target["centers_m"], p, target["widths_m"])
        np.testing.assert_allclose(values, obs@(p/target["deposited_W"].sum()),
                                   rtol=1e-10, atol=1e-19)
        return dict(power_W=p.tolist(), values_K=values.tolist(),
                    passed=(valid & (abs(values-truth) <= .01*abs(truth))).tolist())

    fit["base"] = record(power)
    for key, delta in (("tied", 0.), ("near", 1e-7), ("free", None)):
        limit = None if delta is None else fit["relative_l1"]+delta
        rows = envelope(**args, observations=obs, l1_limit=limit)["endpoints"]
        for i, pair in enumerate(rows):
            for row in pair:
                if "power_W" in row:
                    row.pop("values")
                    row.update(record(row.pop("power_W")))
            if not valid[i] or not all("values_K" in row for row in pair):
                continue
            ends = [row["values_K"][i] for row in pair]
            if ends[0] < truth[i] < ends[1]:
                f = (truth[i]-ends[0])/(ends[1]-ends[0])
                pair.append(dict(fraction=f, **record((1-f)*np.array(pair[0]["power_W"])
                                                        +f*np.array(pair[1]["power_W"]))))
        fit[key] = rows
    return fit


def cases(pair, weights):
    solutions = [optical(pair, weights, i) for i in (0, 1)]
    for axis, frame in (("z", np.eye(3)), ("x", np.eye(3)[[2, 0, 1]])):
        volumes = [point_heat(out, source="synthetic", axes_bench=frame) for out in solutions]
        sources = [dict(points_m=v["points_m"], power_W=v["power_W"]) for v in volumes]
        low, ref = [observe(**s) for s in sources]
        valid = (abs(ref) > 1e-12) & (abs(low-ref) <= 1e-4*abs(ref))
        for n in (8, 12):
            grid = deposit(**sources[1], shape=[n]*3, spacing_m=[L/n]*3, origin_m=BOX["origin_m"])
            grid.update(k_W_mK=K, faces={"z-": dict(temperature_K=BATH)})
            out = physics(dict(kind="thermal", grid=grid))
            centers = np.asarray(out["grid"]["centers_m"])
            p = np.asarray(out["power_W"])
            cube = inscribe(centers_m=centers, deposited_W=p, center_m=[0]*3,
                            radius_m=R*1e-9, side_m=L/n)
            for kind in ("point", "uniform", "interior"):
                if kind == "interior":
                    idx = cube["indices"]
                    omitted = cube["omitted_W"]
                    target = {k: cube[k] for k in ("centers_m", "deposited_W", "widths_m")}
                else:
                    idx = np.flatnonzero(p)
                    omitted = 0.
                    target = dict(centers_m=centers[idx], deposited_W=p[idx],
                                  widths_m=None if kind == "point" else np.full((len(idx), 3), L/n))
                yield dict(pair=pair, weights=[[w.real, w.imag] for w in weights], axis=axis,
                           n=n, kind=kind, omitted_W=omitted, indices=idx.tolist(),
                           target={k: a.tolist() if a is not None else a for k, a in target.items()},
                           reference_K=ref.tolist(), refinement_K=(low-ref).tolist(), valid=valid.tolist(),
                           **trial(sources[1], target, ref, valid))


if __name__ == "__main__":
    for pair in ((-1, 0, 1), (-2, 1, 2)):
        for weights in ((1, .25j, .7), (.5-.5j, 1+.3j, .6)):
            for row in cases(pair, weights):
                print(json.dumps(row, allow_nan=False), flush=True)
