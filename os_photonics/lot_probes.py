"""Compare planned and observed spectra of a finished part."""
import json
import math
import sys

from . import session
from .spectra import read_spectrum, rectangular_band


def _result(saved):
    if (saved.get("schema") != "os-photonics/study/1" or
            saved["input"].get("utility") not in ("coating_manifest", "coating_lot")):
        raise ValueError("expected a saved coating lot")
    return saved["result"]


def _models(result, unit, site):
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


def plan(*, saved, unit, probes, site=None, band=None):
    """Find resolvable pairs at user-specified conditions and absolute power error."""
    return _plan(_result(saved), unit, probes, site, band)


def _plan(result, unit, probes, site, band):
    models, unavailable = _models(result, unit, site)
    fields = {"wavelength_nm", "angle_deg", "polarization", "quantity", "abs_error"}
    if not isinstance(probes, list) or not probes:
        raise ValueError("supply at least one point measurement")
    reports = []
    with session() as run:
        for probe in probes:
            if (not isinstance(probe, dict) or set(probe) != fields or probe["quantity"] not in ("R", "T")
                    or probe["polarization"] not in ("s", "p", "unpolarized")
                    or any(type(probe[k]) not in (int, float) or not math.isfinite(probe[k])
                           for k in ("wavelength_nm", "angle_deg", "abs_error"))
                    or probe["wavelength_nm"] <= 0 or abs(probe["angle_deg"]) >= 90
                    or probe["abs_error"] < 0):
                raise ValueError("specify R or T, polarization and absolute fraction error")
            ray = {k: probe[k] for k in ("angle_deg", "wavelength_nm", "polarization")}
            states = ("s", "p") if ray["polarization"] == "unpolarized" else [ray["polarization"]]
            samples = [dict(ray, polarization=p, weight=1/len(states)) for p in states]
            if band is not None:
                samples = rectangular_band([dict(samples=samples)], **band)[0]["samples"]
            predicted = []
            for index, model in enumerate(models):
                try:
                    cases = [dict(model["model"], wavelength_nm=r["wavelength_nm"],
                                  angle_deg=r["angle_deg"], polarization=r["polarization"])
                             for r in samples]
                    values = run(cases)
                    value = math.fsum(r["weight"]*v["result"][probe["quantity"]]
                                      for r, v in zip(samples, values))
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
    return dict(unit=unit, site=site, band=band, unavailable=unavailable, probes=reports,
                models=[dict(material=m["material"], product=m["product"]) for m in models],
                separated=[i for i, row in enumerate(reports) if row["status"] == "separated"])


def compare(*, saved, unit, spectrum, site=None, band=None):
    """Compare a fresh bounded CSV against each retained product without refitting."""
    return _compare(_result(saved), unit=unit, spectrum=spectrum, site=site, band=band)


def _compare(result, *, unit, spectrum, site=None, band=None):
    options = dict(spectrum)
    if "path" in options or not isinstance(options.get("text"), str):
        raise ValueError("embed independent raw spectrum")
    table = read_spectrum(options.pop("text").encode("utf-8"), passive_bounds=True, **options)
    if table["specimen"] != unit or table["kind"] != result["kind"]:
        raise ValueError("match the unit id and observation kind")
    probes, observed = [], []
    for row in table["rows"]:
        for quantity in ("R", "T"):
            if quantity in row:
                probes.append(dict(quantity=quantity, wavelength_nm=row["wavelength_nm"],
                                   angle_deg=row["angle_deg"], polarization=row["polarization"],
                                   abs_error=row["abs_error_"+quantity]))
                observed.append(dict(line=row["line"], value=row[quantity]))
    report = _plan(result, unit, probes, site, band)
    grades = ["compatible"] * len(report["models"])
    for item, reading in zip(report["probes"], observed):
        item["observation"] = reading
        for prediction in item["predictions"]:
            i = prediction["index"]
            if "fraction" not in prediction:
                if grades[i] != "incompatible":
                    grades[i] = "unresolved"
                continue
            residual = prediction["fraction"] - reading["value"]
            prediction.update(residual=residual, within=abs(residual) <= item["probe"]["abs_error"])
            if not prediction["within"]:
                grades[i] = "incompatible"
    for model, grade in zip(report["models"], grades):
        model["agreement"] = grade
    return dict(report, spectrum=table)


if __name__ == "__main__":
    args = json.load(sys.stdin)
    print(json.dumps((compare if "spectrum" in args else plan)(**args), allow_nan=False))
