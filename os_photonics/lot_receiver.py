"""Independent raw film and detector readback from trusted coating archives."""
import argparse
import cmath
import csv
from hashlib import sha256
from fractions import Fraction as Q
import io
import json
import math
from zipfile import ZipFile


def read(path, name="lot"):
    with ZipFile(path) as source:
        index = json.loads(source.read("manifest.json"))
        if index["schema"] not in ("os-photonics/archive/1", "os-photonics/archive/2"):
            raise ValueError("unknown archive")
        line, entry = next(((i,e) for i,e in enumerate(index["entries"],1)
                            if e.get("id") == name), (None,None))
        if not entry or not entry.get("sha256"):
            raise ValueError("missing record")
        data = source.read(f"{line}.json")
        if sha256(data).hexdigest() != entry["sha256"]:
            raise ValueError("record digest mismatch")
        return json.loads(data)


def _rows(text):
    return csv.DictReader(io.StringIO(text.removeprefix("\ufeff"), newline=""))


def _n(rows, w):
    for i,(x,n) in enumerate(rows):
        if w == x:
            return n
        if w < x:
            if i:
                u,m = rows[i-1]
                return m+(n-m)*(w-u)/(x-u)
            break
    raise ValueError("outside material coverage")


def _powers(settings, layers, ray, pol):
    # Propagate unit exit tangential E and normalized H back to the input.
    w = ray["wavelength_nm"]
    n0, ns = settings.get("incident_n",1), settings["substrate_n"]
    if type(n0) not in (int,float) or type(ns) not in (int,float):
        raise ValueError("require constant real half spaces")
    x = n0*math.sin(math.radians(ray["angle_deg"]))

    def mode(n):
        q = cmath.sqrt(n*n-x*x)
        return q, q if pol == "s" else n*n/q

    y0, ys = mode(n0)[1], mode(ns)[1]
    e,h = 1,ys
    for d, indices in reversed(layers):
        q,y = mode(_n(indices,w))
        phase = 2*math.pi*d*q/w
        c,s = cmath.cos(phase), -1j*cmath.sin(phase)
        e,h = c*e+s*h/y, s*y*e+c*h
    t = 2/(e+h/y0)
    return dict(R=abs(e*t-1)**2, T=abs(t)**2*ys.real/y0.real)


def _maps(deposition):
    spec = deposition["spec"]
    if spec.get("back_layers") or "substrate_thickness_nm" in spec["conditions"]:
        raise ValueError("only semi-infinite substrates supported")
    index = {}
    for row in _rows(deposition["constants"]):
        n = complex(float(row["n"]),float(row["k"]))
        index.setdefault(row["material_id"].strip(), []).append((float(row["wavelength_nm"]),n))
    for values in index.values():
        values.sort(key=lambda z:z[0])
    shifts = {(r["unit"],int(r["layer"])):float(r["delta_nm"])
              for r in _rows(deposition.get("drift",""))}
    sites = {}
    for unit,text in deposition["thickness"].items():
        for r in _rows(text):
            i = int(r["layer"])
            d = float(r["thickness_nm"]) + shifts.get((unit,i),0)
            layers = sites.setdefault((unit,r["site"].strip()),[None]*len(spec["layers"]))
            layers[i] = d,index[r["material_id"].strip()]
    return sites


def _meter(spec):
    response = {}
    dark = spec["dark_A"]
    for r in _rows(spec["text"]):
        p,i = float(r["reference_W"]),float(r["raw_A"])
        dp,di = float(r.get("abs_error_W",0)),float(r.get("abs_error_A",0))
        if i+di < dark or i+di >= spec["saturation_A"]:
            continue
        key = float(r["wavelength_nm"]),float(r["angle_deg"]),r["polarization"].strip()
        response[key] = max(0,i-di-dark)/(p+dp),(i+di-dark)/(p-dp)
    return response


def _blend(shapes, point, band, *, errors=None, groups=None):
    weights = {k:Q(v) for k,v in point["weights"].items()}
    if weights.keys() != shapes.keys() or sum(weights.values()) != 1 or min(weights.values()) < 0:
        raise ValueError("invalid shape weights")
    z = {(r["shape"],r["instrument"],r["dark_A"],r["raw_sha256"],r["line"]):
         Q(r["weighted_A_per_W"]) for r in point["weighted_rows"]}
    curve = {}
    for name, files in shapes.items():
        spec = files[band]
        digest = sha256(spec["text"].encode()).hexdigest()
        limits = _meter(spec)
        reader = _rows(spec["text"])
        for row in reader:
            k = float(row["wavelength_nm"]),float(row["angle_deg"]),row["polarization"].strip()
            if k not in limits:
                continue
            lo,hi = (weights[name]*Q(v) for v in limits[k])
            value = lo if lo == hi else z[name,spec["instrument"],spec["dark_A"],digest,reader.line_num]
            if not lo <= value <= hi:
                raise ValueError("weighted response outside raw interval")
            if errors is not None and lo != hi:
                shared = ((spec["instrument"],spec["dark_A"],digest,reader.line_num)
                          if groups is None else (groups[name],spec["instrument"],spec["dark_A"],k))
                position = (value-lo)/(hi-lo)
                if errors.setdefault(shared,position) != position:
                    raise ValueError("inconsistent fractional response in a shared error group")
            curve[k] = curve.get(k,0)+value
    return curve


def _joint(shapes, root, config, roster):
    """Verify a common calibration point directly from the reference files."""
    drift = Q(root["drift_A"])
    errors, checked = {}, []
    fixed = config.get("unit_weights")
    per_unit = config.get("unit_references")
    if fixed is not None:
        points = dict(root["units"])
        if set(points) != set(roster):
            raise ValueError("missing operating point for unit")
        expected = dict(fixed)
        if config.get("references"):
            points[None] = root["reference"]
            expected[None] = config["reference_weights"]
        for name, point in points.items():
            raw = {k:Q(x) for k,x in expected[name].items()}
            total = sum(raw.values())
            if {k:Q(v) for k,v in point["weights"].items()} != {k:x/total for k,x in raw.items()}:
                raise ValueError("incorrect prescribed mixture")
            for band in shapes["baseline"]:
                _blend(shapes, point, band, errors=errors, groups=config.get("endpoint_groups"))
        points = {None:points.get(None)}
    elif per_unit is not None:
        points = root["units"]
        if set(points) != set(roster):
            raise ValueError("missing fitted mixture")
        for point in points.values():
            for band in shapes["baseline"]:
                _blend(shapes, point, band)
    else:
        points = {None:root}

    for name, point in points.items():
        refs = per_unit.get(name,{}) if per_unit is not None else config.get("references") or {}
        for band, spec in refs.items():
            curve = _blend(shapes,point,band)
            support = _meter(spec).keys()
            for shape,files in shapes.items():
                if fixed is None or Q(point["weights"][shape]):
                    support = support & _meter(files[band]).keys()
            reader = _rows(spec["text"])
            for row in reader:
                key = float(row["wavelength_nm"]),float(row["angle_deg"]),row["polarization"].strip()
                if key not in support:
                    raise ValueError("missing reference response")
                p, i = Q(float(row["reference_W"])), Q(float(row["raw_A"]))
                dp, di = Q(float(row.get("abs_error_W",0))), Q(float(row.get("abs_error_A",0)))
                predicted = p*curve[key]+drift+Q(spec["dark_A"])
                margin = di+dp*curve[key]-abs(predicted-i)
                if margin < 0:
                    raise ValueError("incompatible independent reference")
                checked.append(dict(unit=name,band=band,line=reader.line_num,margin_A=float(margin)))
    return dict(references=checked, error_variables=len(errors))


def _operating(case, shapes, material, args, rays):
    """Evaluate the saved shared-row witnesses, never infer a new calibration."""
    info = case.get("continuous",{})
    if not info.get("shared_rows") or "minimum_at" not in info:
        return []
    config = args["continuous"]
    exposures = {(r["unit"],r["band"]):r for file in args.get("exposure_files") or []
                 for r in _rows(file)}
    bands = {b["id"]:b for b in args["protocol"]["receiver"]["bands"]}
    outputs = []
    for endpoint,expected in zip(("minimum_at","maximum_at"),case["pass_count"]):
        root = info[endpoint]
        drift = Q(root["drift_A"])
        if not config["drift_A"][0] <= drift <= config["drift_A"][1]:
            raise ValueError("dark drift outside bounds")
        audit = _joint(shapes,root,config,[u["id"] for u in case["shapes"]["baseline"]["units"]])
        count, readings = 0,[]
        for unit in case["shapes"]["baseline"]["units"]:
            name = unit["id"]
            report = unit.get("report",{})
            if not report.get("checks") or unit["reason"] == "repeated_unit_spectrum":
                count += endpoint == "maximum_at"
                continue
            check, = report["checks"]
            product, = report["batch"]["result"]["products"]
            grades = [v for k,v in check["grades"].items() if k != "receiver"]
            if any((name,b) not in exposures for b in args.get("required_holdouts") or []):
                grades.append("unresolved")
            point = root["units"][name] if "units" in root else root
            for saved in product["bands"]:
                band = saved["id"]
                grades.append(saved.get("power_status",saved["status"]))
                if "detector" not in saved:
                    continue
                curve = _blend(shapes,point,band)
                spec = shapes["baseline"][band]
                settings = bands[band].get("detector",{})
                flux = rays[name,band]
                # Use original rounded sample powers for exact threshold checks.
                samples = saved["detector"]["samples"]
                signal = sum(Q(s["output_W"])*curve[s["wavelength_nm"],s["angle_deg"],s["polarization"]]
                             for s in samples)
                reconstructed = sum(Q(power)*curve[key] for key,power in flux)
                dark = Q(spec["dark_A"])+drift
                raw = signal+dark
                held = exposures.get((name,band))
                ok = (raw < spec["saturation_A"] and signal >= settings.get("min_A",0)
                      and signal <= settings.get("max_A",math.inf))
                residual = None
                if held:
                    if held["saturated"] == "true":
                        ok = False
                    else:
                        residual = raw-Q(float(held["raw_A"]))
                        ok &= abs(residual) <= float(held["tolerance_A"])
                grades.append("pass" if ok else "fail")
                readings.append(dict(unit=name,band=band,raw_A=float(raw),
                                     rebuilt_raw_A=float(reconstructed+dark),
                                     delta_A=float(reconstructed-signal),detector_pass=ok,
                                     residual_A=None if residual is None else float(residual)))
            count += "fail" not in grades and (endpoint == "maximum_at" or
                                               set(grades) <= {"pass","ungraded"})
        outputs.append(dict(material=material,endpoint=endpoint,count=count,
                            expected=expected,readings=readings,calibration=audit))
    return outputs


def compare(record, *, atol_W, atol_A, rtol):
    """Compare powers and net current bounds, leaving acceptance untouched."""
    if any(not math.isfinite(x) or x < 0 for x in (atol_W,atol_A,rtol)):
        raise ValueError("require nonnegative finite tolerances")
    request, result = record["input"], record["result"]
    args = request["arguments"]
    if (request["utility"] != "coating_manifest" or not args.get("deposition")
            or args["protocol"]["design"].get("scenarios")):
        raise ValueError("require deposited stacks without extra design scenarios")
    settings = args["deposition"]["spec"]["conditions"]
    protocol = args["protocol"]
    shapes = {"baseline":protocol.get("detector_files",{}), **(args.get("response_shapes") or {})}
    rows, skipped, operating = [], [], []
    for material, case in result.get("materials",{"baseline":result}).items():
        override = (args.get("material_tables") or {}).get(material,{})
        rays = {}
        sites = _maps(dict(args["deposition"], **override))
        for shape, group in case.get("shapes",{"baseline":case}).items():
            meters = {k:_meter(spec) for k,spec in shapes[shape].items()}
            for unit in group.get("nominal",group)["units"]:
                label = dict(material=material,shape=shape,unit=unit["id"])
                report = unit.get("report",{})
                if not report.get("checks"):
                    skipped.append(dict(label,reason=unit["reason"]))
                    continue
                product, = report["batch"]["result"]["products"]
                if len(protocol["receiver"]["bands"])!=len(product["bands"]):
                    raise ValueError("require matching receiver and product bands")
                for band, saved in zip(protocol["receiver"]["bands"],product["bands"]):
                    name = band["id"]
                    if saved["id"] != name or band.get("uncovered_W") or (
                            "detector" in saved and name not in meters):
                        raise ValueError("require matched covered bands and raw detector CSVs")
                    outputs = dict(known_R_W=0.,known_T_W=0.)
                    if name in meters:
                        outputs.update(low_A=0., high_A=0.)
                    for ray in band["rays"]:
                        pol = ray["polarization"]
                        states = ["s","p"] if pol == "unpolarized" else [pol]
                        for state in states:
                            power = ray["power_W"]/len(states)
                            values = _powers(settings,sites[unit["id"],ray["site"]],ray,state)
                            for key,v in values.items():
                                outputs[f"known_{key}_W"] += power*v
                            if name in meters:
                                key = ray["wavelength_nm"],ray["angle_deg"],state
                                if shape == "baseline":
                                    rays.setdefault((unit["id"],name),[]).append(
                                        (key,power*values[band["quantity"]]))
                                if key not in meters[name]:
                                    raise ValueError("missing detector coverage")
                                for k,q in zip(("low_A","high_A"),meters[name][key]):
                                    outputs[k] += power*values[band["quantity"]]*q
                    expected = {k:saved[k] for k in ("known_R_W","known_T_W")}
                    if name in meters:
                        expected["low_A"],expected["high_A"] = saved["detector"]["current_A"]
                    errors = {k:v-expected[k] for k,v in outputs.items()}
                    matches = all(math.isclose(v,expected[k],rel_tol=rtol,
                                  abs_tol=atol_W if k.endswith("_W") else atol_A) for k,v in outputs.items())
                    rows.append(dict(label, band=name, values=outputs, errors=errors, matches=matches))
        operating.extend(_operating(case,shapes,material,args,rays))
    for row in operating:
        row["matches"] = row["count"] == row["expected"] and all(
            math.isclose(r["raw_A"],r["rebuilt_raw_A"],abs_tol=atol_A,rel_tol=rtol)
            for r in row["readings"])
    status = ("mismatch" if any(not r["matches"] for r in rows+operating) else
              "partial" if skipped or not rows else "match")
    return dict(status=status,rows=rows,operating=operating,skipped=skipped,kind=args["kind"],source=args["source"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    parser.add_argument("--name", default="lot")
    for key in ("atol_W","atol_A","rtol"):
        parser.add_argument("--"+key,type=float,required=True)
    args = parser.parse_args()
    output = compare(read(args.path,args.name),atol_W=args.atol_W,atol_A=args.atol_A,rtol=args.rtol)
    print(json.dumps(output,allow_nan=False))
    raise SystemExit(0 if output["status"] == "match" else 1)
