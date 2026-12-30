"""Discriminate equal-heat states by their spatial readout. #7 comment 8225950949."""
import json
import numpy as np
from os_photonics.port_counts import infer
from os_photonics.equal_heat import extremes
from os_photonics.shell_pair import response, pair_waves
from os_photonics.vector_shell import solve
from vector_shell import FINE, N, R, material
from shell_focus import LIGHT
from port_state import form


def trials(with_cross=False, seed=7019, gains=1., include_power=False):
    rng = np.random.default_rng(seed)
    drift = np.arange(1, 5)*5e-5
    offsets = .8*drift+np.array([1, -1, 1, -1])*5e-7
    beam = dict(**LIGHT, basis="radial", charge=1, focus_nm=[25, -12, 40], radial=12, azimuth=33)
    for j in (1, 3):
        particle = dict(**FINE, radius_nm=R, core=N, shell_index=lambda p: material(p, .003, j))
        row = response(beam=beam, particle=particle, polar=18, azimuth=43, local_heat=True)
        receivers = np.vstack([np.eye(2), np.array([[1, 1], [1, 1j]])/np.sqrt(2)])@row["S"]
        for axis in (2, 0):
            def kernel(points, axis=axis):
                length = 4*R*1e-9
                z = points[:, axis]*1e-9+length/2
                return (length*z-z*z/2)/length**3

            pair = extremes(local_heat=row["local_heat"], kernel=kernel)
            objective = dict(form(pair["observable"]*beam["power_W"]), error=1e-5)
            for end, v in enumerate(pair["states"].T):
                replay = solve(**particle, **pair_waves(beam, v), samples=True)
                sample = replay["samples"]
                target = float(kernel(sample["points_nm"])@(sample["weights_nm3"]*sample["density_W_nm3"]))
                if with_cross:
                    cross = extremes(local_heat=row["local_heat"],
                                     kernel=lambda p: kernel(p, 2-axis))
                    value = float(kernel(sample["points_nm"], 2-axis)@(
                        sample["weights_nm3"]*sample["density_W_nm3"]))
                    constraint = dict(form(cross["observable"]*beam["power_W"]), error=1e-5,
                                      interval=[value-.002, value+.002])
                np.testing.assert_allclose(target, pair["interval"][end]*beam["power_W"], rtol=1e-7)
                predictions = np.r_[0., 1., gains*abs(receivers@v)**2+offsets]
                for scale in (10**8, 10**10, 10**12):
                    counts = rng.poisson(.98*scale*(predictions+.001)).tolist()
                    for model in ("common", "independent", "direct"):
                        size = 2 if model == "direct" else 4
                        extra = drift if model == "independent" else np.zeros(4)
                        signals = [dict(form(np.outer(a.conj(), a)), count=n, error=1e-9+1e-6+w)
                                   for a, n, w in zip(receivers[:size], counts[2:], extra)]
                        case = dict(source=f"synthetic shell j={j} axis={axis} end={end} scale={scale}",
                                    kind="synthetic", dark=counts[0], full=counts[1], signals=signals,
                                    objective=objective, alpha=.05*((size+2)/6), stationary=True,
                                    equal_duration=True, linear_poisson=True, unsaturated=True,
                                    drift=None if model == "independent" else drift[:size].tolist())
                        record = ((j, axis, scale, model), end, case, target,
                                  form(row["absorption"]), replay["heat_W"])
                        if include_power:
                            record = (*record, abs(receivers@v)**2)
                        yield (*record, constraint) if with_cross else record


if __name__ == "__main__":
    previous = {}
    for key, end, case, target, _, _ in trials():
        out = infer(**case)
        row = dict(key=key, end=end, request=case, result=out, target_K=target)
        if out["status"] == "bounded":
            lo, hi = out["interval"]
            row.update(covered=lo <= target <= hi, width_K=hi-lo,
                       passed=lo <= target <= hi and hi-lo <= .01)
            if end == 0:
                previous[key] = hi
            elif key in previous:
                row.update(separated=lo > previous[key], gap_K=lo-previous[key])
        print(json.dumps(row, allow_nan=False), flush=True)
