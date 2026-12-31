"""Compare proposed monochromatic point measurements of a finished part."""
import json
import math
import sys

from . import session


def _models(saved, unit, site):
    if (saved.get("schema") != "os-photonics/study/1" or
            saved["input"].get("utility") not in ("coating_manifest", "coating_lot")):
        raise ValueError("expected a saved coating lot")
    result = saved["result"]
    models, unavailable = [], []
    for material, case in result.get("materials", {"baseline": result}).items():
        # Detector alternatives have identical optical fit membership.
        if "shapes" in case:
            case = case["shapes"]["baseline"]
        units = {u["id"]: u for u in case.get("nominal", case)["units"]}
        if unit not in units:
            raise ValueError("unknown unit id")
        row = units[unit]
        report = row.get("report", {})
        if not report.get("checks") or row["reason"] == "repeated_unit_spectrum":
            unavailable.append(dict(material=material, reason=row["reason"]))
            continue
        for product in report["batch"]["result"]["products"]:
            local = {s["site"]: s["model"] for s in product.get("site_models", [])}
            if (local and site not in local) or (not local and site is not None):
                raise ValueError("specify a registered site only for mapped products")
            models.append(dict(material=material, product=product["id"],
                               model=local[site] if local else product["model"]))
    return models, unavailable


def plan(*, saved, unit, probes, site=None):
    """Find resolvable pairs at user-specified conditions and absolute power error."""
    models, unavailable = _models(saved, unit, site)
    fields = {"wavelength_nm", "angle_deg", "polarization", "quantity", "abs_error"}
    if not isinstance(probes, list) or not probes:
        raise ValueError("supply at least one point measurement")
    reports = []
    with session() as run:
        for probe in probes:
            if (not isinstance(probe, dict) or set(probe) != fields or probe["quantity"] not in ("R", "T")
                    or probe["polarization"] not in ("s", "p")
                    or any(type(probe[k]) not in (int, float) or not math.isfinite(probe[k])
                           for k in ("wavelength_nm", "angle_deg", "abs_error"))
                    or probe["wavelength_nm"] <= 0 or abs(probe["angle_deg"]) >= 90
                    or not 0 <= probe["abs_error"] <= 1):
                raise ValueError("specify monochromatic R or T, s or p, and absolute fraction error")
            ray = {k: probe[k] for k in ("angle_deg", "wavelength_nm", "polarization")}
            predicted = []
            for index, model in enumerate(models):
                try:
                    value = run(dict(model["model"], **ray))["result"][probe["quantity"]]
                except ValueError as exc:
                    predicted.append(dict(index=index, error=str(exc)))
                    continue
                predicted.append(dict(index=index, fraction=value))
            points = sorted((p["fraction"], p["index"]) for p in predicted if "fraction" in p)
            closest = min(((b-a, i, j) for (a,i), (b,j) in zip(points, points[1:])), default=None)
            status, margin, pair = "unresolved", None, None
            if closest and not unavailable and len(points) == len(models):
                margin = closest[0] - 2*probe["abs_error"]
                pair = list(closest[1:])
                status = "separated" if margin > 0 else "overlap"
            reports.append(dict(probe=probe, status=status, min_margin=margin,
                                closest_pair=pair, predictions=predicted))
    return dict(unit=unit, site=site, unavailable=unavailable, probes=reports,
                models=[dict(material=m["material"], product=m["product"]) for m in models],
                separated=[i for i, row in enumerate(reports) if row["status"] == "separated"])


if __name__ == "__main__":
    print(json.dumps(plan(**json.load(sys.stdin)), allow_nan=False))
