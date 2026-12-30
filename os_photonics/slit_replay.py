"""Replay a fixed nondispersive sphere and receiver against complex observations."""
import json
import sys

from . import solve
from .complex_gain import _real, _pair


def _score(delta, limit, margin):
    error = abs(delta)
    if _real(error) < 0 or _real(limit) < 0 or _real(margin) < 0:
        raise ValueError("negative budget")
    return dict(error=error, within=error <= limit,
                status="within" if error+margin <= limit else
                       "outside" if error > limit+margin else "unresolved")


def _summary(scores):
    return dict(passed=sum(s["within"] for s in scores), total=len(scores),
                status=next((k for k in ("outside","unresolved")
                             if any(s["status"] == k for s in scores)), "within"))


def _jobs(*, source, layers, steps, max_order, force_irradiance_W_m2,
           slit_half_deg, gain, gain_center, gain_error, offset_deg, offset_limit_deg,
           drift_limit_deg, amplitude_error, force_error_N, amplitude_margin,
           force_margin_N, exposures, slit_slope=0, slit_phase_rad=0):
    u,v = _pair(gain)
    a,b = _pair(gain_center)
    radius = _real(gain_error)
    if radius < 0 or (u-a)**2+(v-b)**2 > radius**2:
        raise ValueError("gain outside prior")
    base, limit, drift_limit = map(_real,(offset_deg,offset_limit_deg,drift_limit_deg))
    if abs(base) > limit or drift_limit < 0:
        raise ValueError("invalid pointing bounds")
    for budget in (amplitude_error, force_error_N, amplitude_margin, force_margin_N):
        if _real(budget) < 0:
            raise ValueError("negative error or margin")
    _real(slit_half_deg)
    jobs = []
    shifts = [base]
    ids = set()
    for row in exposures:
        keys = {"id","split","wavelength_nm","counter","drift_deg","samples"}
        if set(row) not in (keys,keys|{"force_N"}) or row["split"] not in ("fit","holdout"):
            raise ValueError("unknown exposure format or split")
        key = row["id"]
        if not isinstance(key,str) or not key.strip() or key in ids:
            raise ValueError("use unique nonempty exposure IDs")
        ids.add(key)
        shift = base + _real(row["drift_deg"])
        shifts.append(shift)
        if abs(shift) > limit or not row["samples"]:
            raise ValueError("expected in-range pointing and nonempty samples")
        angles = []
        for sample in row["samples"]:
            if set(sample) != {"angle_deg","S1","S2"}:
                raise ValueError("supply both complex components")
            angles.append(float(_real(sample["angle_deg"])+shift))
            _pair(sample["S1"])
            _pair(sample["S2"])
        if "force_N" in row:
            _real(row["force_N"])
        jobs.append(dict(task="radialsphere", source=source, layers=layers,
                         max_order=max_order, steps=steps, slit_half_deg=slit_half_deg,slit_slope=slit_slope,slit_phase_rad=slit_phase_rad,
                         force_irradiance_W_m2=force_irradiance_W_m2,
                         wavelength_nm=row["wavelength_nm"], angles_deg=angles,
                         counter=dict(amplitude=row["counter"])))
    if not jobs or max(shifts)-min(shifts) > drift_limit:
        raise ValueError("empty study or pairwise drift exceeds budget")

    return jobs


def replay(*, source, layers, steps, max_order, force_irradiance_W_m2,
           slit_half_deg, gain, gain_center, gain_error, offset_deg, offset_limit_deg,
           drift_limit_deg, amplitude_error, force_error_N, amplitude_margin,
           force_margin_N, exposures, slit_slope=0, slit_phase_rad=0):
    """No optimization. Margins apply once to each final absolute difference."""
    jobs = _jobs(source=source,layers=layers,steps=steps,max_order=max_order,
                 force_irradiance_W_m2=force_irradiance_W_m2,slit_half_deg=slit_half_deg,slit_slope=slit_slope,slit_phase_rad=slit_phase_rad,
                 gain=gain,gain_center=gain_center,gain_error=gain_error,offset_deg=offset_deg,
                 offset_limit_deg=offset_limit_deg,drift_limit_deg=drift_limit_deg,
                 amplitude_error=amplitude_error,force_error_N=force_error_N,
                 amplitude_margin=amplitude_margin,force_margin_N=force_margin_N,exposures=exposures)
    splits = {"fit": [], "holdout": []}
    reports = []
    for row, out in zip(exposures, solve(jobs)):
        standing = out["result"]["standing"]
        scores = splits[row["split"]]
        samples = []
        for observed, field in zip(row["samples"], standing["slit"]["angular"]):
            sample = dict(shifted_deg=field["angle_deg"])
            for name in ("S1","S2"):
                value = complex(*gain)*complex(*field[name])
                score = _score(value-complex(*observed[name]), amplitude_error, amplitude_margin)
                sample[name] = dict(predicted=[value.real,value.imag], **score)
                scores.append(score)
            samples.append(sample)
        report = dict(id=row["id"], split=row["split"], wavelength_nm=row["wavelength_nm"],
                      samples=samples, predicted_force_N=standing["longitudinal_N"])
        if "force_N" in row:
            score = _score(standing["longitudinal_N"]-row["force_N"], force_error_N, force_margin_N)
            scores.append(score)
            report["force_N"] = score
        reports.append(report)
    result = {k:_summary(s) for k,s in splits.items() if s}
    return dict(source=source, exposures=reports, **result,
                status=_summary(splits["fit"]+splits["holdout"])["status"])


if __name__ == "__main__":
    json.dump(replay(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
