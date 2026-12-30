"""Held temperature ranges. #7 comment 8229377312."""
import json
import numpy as np
from os_photonics.thermal_modes import project, match, envelope
from green_thermal_modes import BOX, MODES, optical, point_heat, physics, deposit, K, L, BATH

HELD = [[0, 0, 1], [0, 2, 0], [1, 0, 1], [0, 1, 1], [2, 1, 0], [1, 1, 1]]
ALL = dict(BOX, modes=MODES+HELD)


def trial(pair, weights, audit=None):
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
            args = dict(points_m=centers, power_W=out["power_W"], **dict(BOX, modes=HELD))
            cont = project(**args)
            fv = project(**args, shape=[n]*3)
            scale = fv["eigenvalue_m2_inv"]/cont["eigenvalue_m2_inv"]
            obs = fv["basis"].T*b["total_W"]/(K*L**3*fv["eigenvalue_m2_inv"][:, None])
            truth = ref[-len(HELD):]
            valid = (abs(truth) > 1e-12) & (abs(low[-len(HELD):]-truth) <= 1e-4*abs(truth))
            bands = truth[:, None]+abs(truth[:, None])*np.array([-.01, .01])
            for limit in ([None, fit["relative_l1"]+1e-7] if "relative_l1" in fit else [None]):
                if audit is not None:
                    yield audit(pair, weights, axis, n, source, centers, out["power_W"],
                                obs[valid], bands[valid], limit, valid)
                    continue
                result = envelope(**source, **BOX, centers_m=centers, deposited_W=out["power_W"],
                                  observations=obs[valid], bands=bands[valid], l1_limit=limit)

                def check(item):
                    if "power_W" not in item:
                        return item
                    p = item["power_W"]
                    temp = project(**dict(args, power_W=p), shape=[n]*3)["projection_K"]
                    np.testing.assert_allclose(temp[valid], item["values"], atol=1e-20, rtol=1e-10)
                    return dict(status=item["status"], l1=item["relative_l1"], residual=item["residual"],
                                discrete_K=temp.tolist(), mapped_K=(temp*scale).tolist(),
                                nonzero_W=[[int(i), p[i]] for i in np.flatnonzero(p)])

                def replay_joint(result):
                    joint = check(result["joint"])
                    if "power_W" in result["joint"]:
                        trial_grid = dict(grid, generation_W_m3=(
                            result["joint"]["power_W"]/(L/n)**3).tolist())
                        replay = physics(dict(kind="thermal", grid=trial_grid))
                        actual = (np.array(replay["temperature_K"])-BATH)@fv["basis"]/len(centers)
                        joint.update(physics_K=actual.tolist(), replay_pass=bool(np.all(
                            abs(actual[valid]-truth[valid]) <= .01*abs(truth[valid]))))
                    return joint

                joint = replay_joint(result)
                inner = None
                if joint["status"] == "witness":
                    narrower = truth[:, None]+abs(truth[:, None])*np.array([-.0099, .0099])
                    inner = replay_joint(envelope(
                        **source, **BOX, centers_m=centers, deposited_W=out["power_W"],
                        observations=obs[valid], bands=narrower[valid], l1_limit=limit))
                yield dict(pair=pair, weights=[[z.real, z.imag] for z in weights], axis=axis,
                           n=n, limit=limit, fit=fit["status"], modes=HELD, valid=valid.tolist(),
                           reference_K=truth.tolist(), joint=joint, inner=inner,
                           endpoints=[dict(index=int(i), low=check(a), high=check(c))
                                      for i, (a, c) in zip(np.flatnonzero(valid), result["endpoints"])])


if __name__ == "__main__":
    for pair in ((-1, 0, 1), (-2, 1, 2)):
        for weights in ((1, .25j, .7), (.5-.5j, 1+.3j, .6)):
            for row in trial(pair, weights):
                print(json.dumps(row, allow_nan=False))
