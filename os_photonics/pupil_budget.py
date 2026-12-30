"""Separate common and independent pupil calibration changes at fixed duty."""
from fractions import Fraction
import json
import math
import sys

from .pupil_stokes import SharedMonitor
from .sector_pupil import _number, _interval


def _pair(row):
    if not isinstance(row, (list, tuple)) or len(row) != 2:
        raise ValueError("expected two registration components")
    return tuple(map(_number, row))


def _rounded(value, high):
    v = float(value)
    if (_number(v) < value if high else _number(v) > value):
        return math.nextafter(v, math.inf if high else -math.inf)
    return v


def _span(values):
    return [_rounded(min(values), False), _rounded(max(values), True)]


def _merge(rows):
    lo = min(row["residual_W"][0] for row in rows)
    hi = max(row["residual_W"][1] for row in rows)
    status = "below" if hi < 0 else "above" if lo > 0 else "unresolved"
    extra = {key: min(row["extra_shift"][key] for row in rows) if status != "unresolved" else 0.
             for key in ("u", "v", "equal")}
    return dict(status=status, residual_W=[lo, hi], extra_shift=extra)


def compare(*, design, assessment, source, common, independent, fwhm_nm=(0, 0),
            panels=1, spectral_panels=4, cutoff_sigma=4, reading_family=None,
            transfer_method="disk", subtiles=(1,1), profile=None):
    """One common factor in [-1,1], plus independent symmetric radii."""
    if not isinstance(source, str) or not source.strip() or type(panels) is not int or panels < 1:
        raise ValueError("declare calibration provenance and a positive panel count")
    if set(common) != {"center_nm", "scale", "pilot", "target"} or set(independent) != {
            "center_nm", "scale", "shift"}:
        raise ValueError("supply common slopes and independent residual radii")
    if any(k in assessment for k in ("shift_u", "shift_v", "allocate")):
        raise ValueError("specify shifts through the budget model only")
    slope, scale = _number(common["center_nm"]), _number(common["scale"])
    dc, ds = _number(independent["center_nm"]), _number(independent["scale"])
    pilot, target = _pair(common["pilot"]), _pair(common["target"])
    free = _pair(independent["shift"])
    center = _number(design["target_nm"])
    width = _interval(fwhm_nm)
    if min(dc, ds, *free, *width) < 0 or center <= abs(slope)+dc or 1 <= abs(scale)+ds:
        raise ValueError("require nonnegative radii and positive wavelengths and scales")
    if profile is not None and (width[1] != 0 or transfer_method != "profile"):
        raise ValueError("use profile transfer without Gaussian width")
    monitor = SharedMonitor(**design)
    stack = design["stack"]
    # Only constant-index films on semi-infinite substrates can absorb
    # the coating scale completely into the wavelength in this model.
    ratio = "substrate_thickness_nm" not in stack and all(
        type(n) in (float, int) for n in [stack["substrate_n"]]+[r["n"] for r in stack.get("layers", [])])
    cache = {}

    def optics(interval, coupled):
        corners = [(center+slope*x+e, 1+scale*y+f) for x in interval
                   for y in ([x] if coupled else interval) for e in (-dc, dc) for f in (-ds, ds)]
        if ratio:
            band = _span([c/s for c, s in corners])
            linewidth = _span([w/s for _, s in corners for w in width])
            scales = [1, 1]
        else:
            band = _span([c for c, _ in corners])
            linewidth = _span(width)
            scales = _span([s for _, s in corners])
        if profile is not None:
            spread = _span([1/s for _,s in corners]) if ratio else [1,1]
            key = (*band,*spread,*scales)
            if key not in cache:
                cache[key] = monitor.profile(source=source, center_nm=band, profile=profile,
                                             offset_scale=spread, scale_range=scales, subtiles=subtiles)
            return cache[key]
        key = (*band, *linewidth, *scales)
        if key not in cache:
            cache[key] = monitor.transfer(source=source, center_nm=band, fwhm_nm=linewidth,
                                          scale_range=scales, spectral_panels=spectral_panels,
                                          cutoff_sigma=cutoff_sigma, transfer_method=transfer_method,
                                          subtiles=subtiles)
        return cache[key]

    def registration(interval, coupled):
        return [_span([p*x-t*y+e for x in interval for y in ([x] if coupled else interval)
                       for e in (-r, r)]) for p, t, r in zip(pilot, target, free)]

    full = (-1, 1)
    box = registration(full, False)
    separate = optics(full, False)
    report = dict(source=source, common=common, independent=independent, panels=panels,
                  recipe=monitor.recipe(), effective_wavelength=ratio, fwhm_nm=fwhm_nm,
                  independent_shift=box, independent_transfer=separate.recipe()["transfer"])

    if profile is not None:
        report.pop("fwhm_nm")
        report["profile"] = profile
    if reading_family is None:
        reading_family = [assessment["readings"]]
    elif not isinstance(reading_family, list) or not reading_family or "readings" in assessment:
        raise ValueError("supply readings or a nonempty family of calibration alternatives")

    def measure(model, shift):
        cases = []
        for readings in reading_family:
            config = dict(assessment, readings=readings, shift_u=shift[0], shift_v=shift[1])
            result = model.assess(**config, allocate=True)
            if result["status"] != "incompatible":
                cases.append(result)
        if not cases:
            return dict(status="incompatible", reason="no compatible calibration alternative")
        return dict(_merge(cases), transfer=cases[0]["transfer"])

    baseline = measure(separate, box)
    if baseline["status"] == "incompatible":
        return dict(report, status="incompatible", reason=baseline)
    report["independent_box"] = _merge([baseline])
    report["shared_position"] = _merge([measure(separate, registration(full, True))])
    optical, joint, details = [], [], []
    for i in range(panels):
        segment = [Fraction(2*j-panels, panels) for j in (i, i+1)]
        model = optics(segment, True)
        shift = registration(segment, True)
        optical.append(measure(model, box))
        point = measure(model, shift)
        joint.append(point)
        details.append(dict(factor=_span(segment), transfer=point["transfer"],
                            shift=shift, residual_W=point["residual_W"], extra_shift=point["extra_shift"]))
    return dict(report, shared_optics=_merge(optical), shared_all=_merge(joint), segments=details)


if __name__ == "__main__":
    print(json.dumps(compare(**json.load(sys.stdin)), allow_nan=False))
