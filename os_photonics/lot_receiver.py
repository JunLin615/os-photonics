"""Independent raw film and detector readback from trusted coating archives."""
import argparse
import cmath
import csv
from hashlib import sha256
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
        response[key] = max(0,i-dark-di)/(p+dp),(i-dark+di)/(p-dp)
    return response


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
    rows, skipped = [], []
    for material, case in result.get("materials",{"baseline":result}).items():
        override = (args.get("material_tables") or {}).get(material,{})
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
                for band, saved in zip(protocol["receiver"]["bands"],product["bands"],strict=True):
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
    status = ("mismatch" if any(not r["matches"] for r in rows) else
              "partial" if skipped or not rows else "match")
    return dict(status=status,rows=rows,skipped=skipped,kind=args["kind"],source=args["source"])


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
