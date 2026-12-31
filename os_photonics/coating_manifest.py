"""Resume finite coating lots from a fixed roster and embedded raw acquisitions."""
import csv
import hashlib
import io
import json
import math
import sys
from copy import deepcopy

from .lot_gain import assess
from .deposition import import_batch, site_map, design_candidate
from .detector_csv import transfer_gain
from .coating_lot import _count, solve as screen


def _rows(text, columns):
    if not isinstance(text, str):
        raise ValueError("embed UTF-8 CSV text")
    reader = csv.DictReader(io.StringIO(text.removeprefix("\ufeff"), newline=""), strict=True)
    if sorted(reader.fieldnames or []) != sorted(columns.split(",")):
        raise ValueError("expected columns " + columns)
    for row in reader:
        if None in row or None in row.values():
            raise ValueError(f"ragged CSV at line {reader.line_num}")
        yield reader.line_num, row


def _digest(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _drift(text, names, count):
    """Require explicitly paired front/rear layer offsets, including zeros."""
    offsets = {unit: [None]*count for unit in names}
    for line, row in _rows(text, "unit,layer,delta_nm"):
        unit, i, delta = row["unit"], int(row["layer"]), float(row["delta_nm"])
        if (unit not in offsets or not 0 <= i < count or not math.isfinite(delta)
                or offsets[unit][i] is not None):
            raise ValueError(f"invalid or repeated drift at line {line}")
        offsets[unit][i] = delta
    if any(None in layers for layers in offsets.values()):
        raise ValueError("supply one thickness shift per declared unit and layer")
    return offsets


def _witnesses(protocol, deposition):
    """Pair independent witness film tables and absolute maps with one process case."""
    receiver = protocol["receiver"]
    calibration = receiver["calibration"]
    specimens = deepcopy(calibration["specimens"])
    by_id = {s["id"]: s for s in specimens if not s.get("use_product")}
    files = deposition["witnesses"]
    if not isinstance(files, dict) or not files or not files.keys() <= by_id.keys():
        raise ValueError("name mapped witness specimens only")
    evidence = {}
    for name, item in files.items():
        if set(item) != {"source", "constants", "thickness", "site"}:
            raise ValueError("provide witness source, constants, thickness and site")
        mapping = by_id[name]["layers"]
        front = deposition["spec"]["layers"]
        if any(type(m["index"]) is not int or not 0 <= m["index"] < len(front)
               or m["scale"] != 1 or "witness_n" in m or "witness_thickness_nm" in m
               for m in mapping):
            raise ValueError("absolute witness records require unmodified front layers with unit scale")
        spec = deposition["spec"]
        settings = dict(source=item["source"], kind=spec["kind"], batch=spec["batch"],
                        instrument=spec["instrument"], conditions={},
                        layers=[dict(front[m["index"]], thickness_nm=0) for m in mapping])
        batch = import_batch(settings, item["constants"].encode(), item["thickness"].encode())
        sites = {p["id"]: p for p in site_map(batch)["points"]}
        if item["site"] not in sites:
            raise ValueError("unknown witness site")
        values = sites[item["site"]]["delta_nm"]
        for m, layer, d in zip(mapping, batch["layers"], values):
            m.update(witness_n=layer["n"], witness_thickness_nm=d)
        evidence[name] = dict(batch["provenance"], site=item["site"], thickness_nm=values,
                              indices=[m["index"] for m in mapping])
    return dict(protocol, receiver=dict(receiver, calibration=dict(calibration, specimens=specimens))), evidence


def _deposited(protocol, deposition, names, kind):
    spec = deposition["spec"]
    constants = deposition["constants"].encode("utf-8")
    thickness = deposition["thickness"]
    design = protocol["design"]
    if (design["task"] != "design" or "candidates" in design or "site_maps" in protocol
            or "site_map" in protocol["receiver"]["calibration"] or spec["kind"] != kind
            or not isinstance(thickness, dict) or not thickness.keys() <= names.keys()):
        raise ValueError("supply deposition for declared units and a design without candidates or maps")
    maps, digests = {}, {}
    layers = spec["layers"] + spec.get("back_layers", [])
    shifts = _drift(deposition["drift"], names, len(layers)) if "drift" in deposition else None
    candidate = None
    for unit, text in thickness.items():
        batch = import_batch(spec, constants, text.encode("utf-8"))
        if candidate is None:
            candidate = design_candidate(batch)
        mapping = site_map(batch)
        if shifts is not None:
            for point in mapping["points"]:
                shifted = [d+shift for d, shift in zip(point["delta_nm"], shifts[unit])]
                if any(not 0 <= float(layer["thickness_nm"])+d < math.inf
                       for layer, d in zip(layers, shifted)):
                    raise ValueError("drift produced a nonphysical thickness")
                point["delta_nm"] = shifted
            mapping["provenance"] = dict(mapping["provenance"], drift_sha256=_digest(deposition["drift"]),
                                         drift_nm=shifts[unit])
        maps[unit] = {spec["batch"]: mapping}
        digests[unit] = batch["provenance"]["thickness_sha256"]
    raw = dict(constants_sha256=hashlib.sha256(constants).hexdigest(), thickness_sha256=digests,
               pending=[name for name in names if name not in maps])
    if shifts is not None:
        raw.update(drift_sha256=_digest(deposition["drift"]), drift_nm=shifts, drift_source=spec["source"])
    if "witnesses" in deposition:
        protocol, raw["witnesses"] = _witnesses(protocol, deposition)
    if candidate is not None:
        protocol = dict(protocol, design=dict(design, candidates=[candidate]))
    return protocol, maps, raw


def prepare(*, source, kind, manifest, spectra, protocol, min_pass,
            exposure_files=None, required_holdouts=None, site_maps=None, deposition=None):
    """Bind embedded inputs without dereferencing any CSV identifiers."""
    names, assigned = {}, set()
    for line, row in _rows(manifest, "unit,spectrum"):
        unit, key = row["unit"], row["spectrum"]
        if (not unit.strip() or not key.strip() or unit.strip() != unit or
                key.strip() != key or key in assigned):
            raise ValueError(f"invalid unit or repeated spectrum at line {line}")
        names.setdefault(unit, []).append(key)
        assigned.add(key)
    if not isinstance(spectra, dict) or not spectra.keys() <= assigned:
        raise ValueError("expected spectra keyed by declared acquisition ids")
    if deposition is not None:
        if site_maps is not None:
            raise ValueError("choose site_maps or raw deposition")
        protocol, site_maps, deposited = _deposited(protocol, deposition, names, kind)
    maps = {} if site_maps is None else site_maps
    if not isinstance(maps, dict) or not maps.keys() <= names.keys():
        raise ValueError("site maps require declared units")
    if maps and "site_maps" in protocol:
        raise ValueError("choose common or per-unit site maps")
    for item in spectra.values():
        if ("path" in item or not isinstance(item.get("text"), str)
                or item.get("kind") != kind):
            raise ValueError("embed raw spectra of the declared kind")
    known = {b["id"] for b in protocol["receiver"]["bands"] if "detector" in b
             or b["id"] in protocol.get("detector_files", {})}
    held, provenance = {}, []
    columns = "unit,band,source,kind,saturated,raw_A,tolerance_A"
    if exposure_files is not None and not isinstance(exposure_files, list):
        raise ValueError("expected a list of exposure CSV texts")
    for index, text in enumerate(exposure_files or []):
        digest = _digest(text)
        for line, row in _rows(text, columns):
            unit, band = row["unit"], row["band"]
            if (unit not in names or band not in known or band in held.get(unit, {})
                    or row["kind"] != kind or not row["source"].strip()):
                raise ValueError(f"invalid or repeated exposure at file {index}, line {line}")
            reading = dict(source=row["source"], kind=kind)
            if row["saturated"] == "true" and row["raw_A"] == row["tolerance_A"] == "":
                reading["saturated"] = True
            elif row["saturated"] == "false":
                current, error = float(row["raw_A"]), float(row["tolerance_A"])
                if not math.isfinite(current) or not 0 <= error < math.inf:
                    raise ValueError("expected finite current and nonnegative tolerance")
                reading.update(raw_A=current, tolerance_A=error)
            else:
                raise ValueError("use true with empty currents or false with both readings")
            held.setdefault(unit, {})[band] = reading
            provenance.append(dict(unit=unit, band=band, file=index, line=line, raw_sha256=digest))
    records, pending = {}, {}
    for unit, keys in names.items():
        missing = [key for key in keys if key not in spectra]
        if missing:
            pending[unit] = missing
            continue
        if deposition is not None and unit not in maps:
            continue
        record = dict(files=[spectra[key] for key in keys], holdouts=held.get(unit, {}))
        if unit in maps:
            record["site_maps"] = maps[unit]
        records[unit] = record
    lot = dict(source=source, kind=kind, roster=list(names), records=records,
               min_pass=min_pass, protocol=protocol, required_holdouts=required_holdouts)
    raw = dict(manifest_sha256=_digest(manifest), pending=pending, exposures=provenance,
               spectra={key: _digest(item["text"]) for key, item in spectra.items()})
    if deposition is not None:
        raw["deposition"] = deposited
    return lot, raw


def _single(*, shared_gain=None, references=None, **arguments):
    lot, raw = prepare(**arguments)
    units = screen(**lot)["units"]
    by_id = {u["id"]: u for u in units}
    sources = {}
    # Include already supplied evidence from incomplete units in duplicate checks.
    for _, row in _rows(arguments["manifest"], "unit,spectrum"):
        digest = raw["spectra"].get(row["spectrum"])
        if digest:
            sources.setdefault(digest, []).append(by_id[row["unit"]])
    nominal = _count(lot["source"], lot["kind"], lot["min_pass"], units, sources)
    transfer = None
    if references is not None:
        if shared_gain is not None:
            raise ValueError("choose shared_gain or independent references")
        protocol = lot["protocol"]
        files = protocol.get("detector_files", {})
        if any("detector" in b and b["id"] not in files for b in protocol["receiver"]["bands"]):
            raise ValueError("reference transfer requires detector_files for every detector")
        transfer = transfer_gain(files, references)
        shared_gain = transfer["shared_gain"]
        if shared_gain is None:
            return dict(source=lot["source"], kind=lot["kind"], status="unresolved",
                        min_pass=lot["min_pass"], pass_count=[0, len(units)],
                        units=[dict(id=u["id"], status="unresolved") for u in units],
                        nominal=nominal, transfer=transfer, acquisitions=raw)
    result = nominal if shared_gain is None else assess(nominal, lot["protocol"], shared_gain)
    if transfer is not None:
        result["transfer"] = transfer
    return dict(result, acquisitions=raw)


def _shapes(*, response_shapes=None, continuous=None, **arguments):
    """Keep each alternative meter curve fixed across the entire lot."""
    joint_mode = continuous is not None and continuous.get("shared_rows") is True
    if continuous is not None and ((not response_shapes and not joint_mode)
                                   or arguments.get("shared_gain") is not None
                                   or arguments.get("references") is not None):
        raise ValueError("continuous requires response_shapes without references or gain")
    baseline = _single(**arguments)
    if response_shapes is None:
        if not joint_mode:
            return baseline
        response_shapes = {}
    protocol = arguments["protocol"]
    files = protocol.get("detector_files", {})
    if (not files or not isinstance(response_shapes, dict) or (not response_shapes and not joint_mode)
            or "baseline" in response_shapes):
        raise ValueError("expected named alternatives to baseline detector_files")
    results = {"baseline": baseline}
    for name, variant in response_shapes.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(variant, dict)
                or variant.keys() != files.keys()):
            raise ValueError("each named shape must cover the same detector file bands")
        for band, original in files.items():
            item = variant[band]
            if any(item[k] != original[k] for k in ("instrument", "kind", "dark_A", "saturation_A")):
                raise ValueError("only vary the detector curve, retaining meter and thresholds")
        updated = dict(protocol, detector_files=variant)
        results[name] = _single(**dict(arguments, protocol=updated))
    combined = _combined("shapes", results)
    if continuous is not None:
        if joint_mode:
            from .lot_joint import assess as joint
            settings = {k: v for k, v in continuous.items() if k != "shared_rows"}
            return joint(combined, protocol, {"baseline": files, **response_shapes}, **settings)
        from .lot_blend import assess as blend
        return blend(combined, protocol, next(iter(response_shapes.values())), **continuous)
    return combined


def _combined(field, results):
    baseline = results["baseline"]
    low = min(r["pass_count"][0] for r in results.values())
    high = max(r["pass_count"][1] for r in results.values())
    minimum = baseline["min_pass"]
    status = "pass" if low >= minimum else "fail" if high < minimum else "unresolved"
    units = []
    for group in zip(*(r["units"] for r in results.values())):
        grades = {row["status"] for row in group}
        units.append(dict(id=group[0]["id"], status=group[0]["status"] if len(grades) == 1
                          else "unresolved"))
    return dict(source=baseline["source"], kind=baseline["kind"], min_pass=minimum,
                status=status, pass_count=[low, high], units=units, **{field: results},
                acquisitions=baseline["acquisitions"])


def _materials(*, material_tables=None, **arguments):
    """Apply one deposited n,k table to all parts and all receiver alternatives."""
    baseline = _shapes(**arguments)
    if material_tables is None:
        return baseline
    deposition = arguments.get("deposition")
    if (not deposition or not isinstance(material_tables, dict) or not material_tables or
            "baseline" in material_tables):
        raise ValueError("name alternatives to the baseline deposition constants")
    results = {"baseline": baseline}
    for name, table in material_tables.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(table, dict)
                or set(table)-{"source","constants","drift","witnesses"} or not ({"constants","drift","witnesses"} & table.keys())
                or not isinstance(table.get("source"), str)
                or not table["source"].strip() or not isinstance(table.get("constants", ""), str)):
            raise ValueError("name each process source and embed constants or thickness drift")
        spec = dict(deposition["spec"], source=table["source"])
        alternative = dict(deposition, spec=spec, constants=table.get("constants", deposition["constants"]))
        if "witnesses" in table:
            alternative["witnesses"] = table["witnesses"]
        if "drift" in table:
            alternative["drift"] = table["drift"]
        results[name] = _shapes(**dict(arguments, deposition=alternative))
    return _combined("materials", results)


def solve(*, verification=None, decision=None, **arguments):
    """Keep supplementary validation separate from original acceptance."""
    result = _materials(**arguments)
    if verification is not None:
        from .lot_probes import _compare, joint_checks
        if not isinstance(verification, list) or not verification:
            raise ValueError("expected a nonempty list of independent spectra")
        result["verification"] = [_compare(result, **item) for item in verification]
        if len(verification) > 1:
            result["joint_verification"] = joint_checks(result["verification"])
    if decision is not None:
        from .lot_probes import _decision
        result["decision"] = _decision(result, **decision)
    return result


def supplement(saved, *, spectra=None, exposure_files=None, thickness=None, verification=None,
               blend_references=None, reference_weights=None, condition_decision=False, unit_references=None):
    """Return a new study request. Never overwrite an acquisition or the old study."""
    request = deepcopy(saved["input"])
    if request.get("utility") != "coating_manifest":
        raise ValueError("expected a coating_manifest study")
    job = request["arguments"]
    if unit_references is not None:
        if ("unit_references" not in job.get("continuous", {}) or
                not isinstance(unit_references, dict) or not unit_references):
            raise ValueError("append unit references to an existing inverse calibration")
        for name, refs in unit_references.items():
            current = job["continuous"]["unit_references"].setdefault(name, {})
            if not isinstance(refs, dict) or not refs or current.keys() & refs.keys():
                raise ValueError("add new unit reference bands only")
            current.update(refs)
    if reference_weights is not None:
        if (not blend_references or "unit_weights" not in job.get("continuous", {})
                or "reference_weights" in job["continuous"]):
            raise ValueError("supply the reference mixture once with new references")
        job["continuous"]["reference_weights"] = reference_weights
    if blend_references is not None:
        if "continuous" not in job or not isinstance(blend_references, dict) or not blend_references:
            raise ValueError("add reference files to a continuous calibration")
        existing = job["continuous"].setdefault("references", {})
        if existing.keys() & blend_references.keys():
            raise ValueError("cannot replace a calibration reference")
        existing.update(blend_references)
    if thickness is not None:
        if "deposition" not in job or thickness.keys() & job["deposition"]["thickness"].keys():
            raise ValueError("add only missing maps to an existing deposition protocol")
        job["deposition"]["thickness"].update(thickness)
    if spectra is not None:
        if job["spectra"].keys() & spectra.keys():
            raise ValueError("cannot replace archived spectra")
        job["spectra"].update(spectra)
    if exposure_files is not None:
        job["exposure_files"] = (job.get("exposure_files") or []) + exposure_files
    if verification is not None:
        job["verification"] = (job.get("verification") or []) + verification
    if condition_decision:
        if not verification or "decision" not in job:
            raise ValueError("provide fresh verification for the existing decision plan")
        job["decision"]["condition"] = True
    settings = ("decision", "continuous", "shared_gain", "references", "response_shapes", "material_tables", "verification")
    prepare(**{k: v for k, v in job.items() if k not in settings})
    return request


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
