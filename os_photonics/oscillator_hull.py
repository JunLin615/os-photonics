"""Exact strength constraints and floating optical replay for a passive film."""
from fractions import Fraction
from itertools import combinations
from math import comb, isfinite
import json
import sys

from . import solve


def _number(value):
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError("finite numeric input required")
    return Fraction(str(value))


def _reduce(rows, width):
    """Reduced rows with a right-hand side in the last column."""
    work = [list(row) for row in rows]
    rank = 0
    for col in range(width):
        pivot = next((i for i in range(rank, len(work)) if work[i][col]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        p = work[rank][col]
        base = work[rank] = [v/p for v in work[rank]]
        for i, row in enumerate(work):
            if i != rank and row[col]:
                work[i] = [x-row[col]*y for x, y in zip(row, base)]
        rank += 1
    if any(row[-1] for row in work[rank:]):
        return None
    return work[:rank]


def _dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def infer(*, case, layer, readings=(), run=solve):
    """Vary nonnegative strengths keeping drive permittivities fixed."""
    if (case.get("task") != "filmbeat" or "strength_path" in case or
            type(layer) is not int or not 0 <= layer < len(case["layers"]) or
            len(readings)>6 or len(case["lines"])>6):
        raise ValueError("use a filmbeat case, one layer and at most six lines and readings")
    spec = case["layers"][layer]["n"]
    if not isinstance(spec,dict) or spec.get("model")!="lorentz" or not 1<=len(spec["terms"])<=10:
        raise ValueError("one to ten Lorentz terms required")
    nominal = run(case)["result"]
    if nominal["status"]!="balanced":
        return dict(status="unresolved",reason="nominal balance")
    terms = [tuple(map(_number,row)) for row in spec["terms"]]
    baseline = _number(spec.get("epsilon_inf",1))
    strengths = tuple(row[0] for row in terms)
    n = len(terms)

    def forms(wavelength):
        w = _number(wavelength)
        if not spec["valid_nm"][0] <= wavelength <= spec["valid_nm"][1]:
            raise ValueError("reading outside model domain")
        real, imag = [], []
        for _,l,g in terms:
            x = l/w
            a,b = 1-x*x,g*x
            real.append(a/(a*a+b*b))
            imag.append(b/(a*a+b*b))
        return real,imag

    drives = [v for line in case["lines"] for v in forms(line["wavelength_nm"])]
    equal = _reduce([v+[_dot(v,strengths)] for v in drives],n)
    dim = n-len(equal)
    # All inequalities use dot(row, strengths) <= right side.
    cuts = [[Fraction(-int(i==j)) for j in range(n)]+[Fraction(0)] for i in range(n)]
    for row in readings:
        if (not isinstance(row.get("source"),str) or not row["source"].strip() or
                row.get("kind") not in ("synthetic","measured","calculated") or
                not set(row).issubset({"wavelength_nm","source","kind","real","imag"}) or
                not ("real" in row or "imag" in row)):
            raise ValueError("use sourced real and/or imaginary relative permittivity intervals")
        for key,v,offset in zip(("real","imag"),forms(row["wavelength_nm"]),(baseline,0)):
            if key in row:
                l,h = map(_number,row[key])
                if l>h:
                    raise ValueError("reversed interval")
                cuts.extend([v+[h-offset],[-x for x in v]+[offset-l]])
    if comb(len(cuts),dim)>1500:
        raise ValueError("reduce active constraint combinations")
    vertices = set()
    for chosen in combinations(cuts,dim):
        reduced = _reduce(equal+list(chosen),n)
        if reduced is None or len(reduced)<n:
            continue
        v = tuple(row[-1] for row in reduced)
        if all(_dot(row[:-1],v)<=row[-1] for row in cuts):
            vertices.add(v)
    summary = dict(drive_rank=n-dim,dimension_before_readings=dim,readings=readings,
                   vertex_count=len(vertices),layer=layer,case=case)
    if not vertices:
        return dict(summary,status="excluded")
    if len(vertices)>128 or len(vertices)*len(case["lines"])**2*len(case["layers"])*(case.get("cells_per_layer",0)+1)>150000:
        raise ValueError("reduce optical replay size")
    requests,records = [],[]
    scale = nominal["scale_J"]
    for vertex in sorted(vertices):
        values = [float(v) for v in vertex]
        if any((x and not y) or not isfinite(y) for x,y in zip(vertex,values)):
            return dict(summary,status="unresolved",reason="strength conversion")
        trial = dict(spec,terms=[[v,*r[1:]] for v,r in zip(values,spec["terms"]) if v])
        layers = list(case["layers"])
        layers[layer] = dict(layers[layer],n=trial)
        requests.append(dict(case,layers=layers))
        error = max(abs(float(_dot(v,[Fraction(x) for x in values])-_dot(v,strengths))) for v in drives)
        records.append(dict(strengths=values,conversion_error=error))
    for record,packet in zip(records,run(requests)):
        result = packet["result"]
        drift = max(abs(result[key]-nominal[key]) for key in
                    ("incident_J","reflected_J","transmitted_J","deficit_J","incoherent_J"))
        if result["status"]!="balanced" or drift>1e-9*scale or record["conversion_error"]>1e-10:
            return dict(summary,status="unresolved",reason="vertex replay")
        record.update(dissipated_J=result["dissipated_J"],port_error_J=drift,
                      closure_J=result["closure_J"])
    records.sort(key=lambda r:r["dissipated_J"])
    return dict(summary,status="model_hull",vertices=records,
                dissipated_J=[records[0]["dissipated_J"],records[-1]["dissipated_J"]])


if __name__=="__main__":
    print(json.dumps(infer(**json.load(sys.stdin)),allow_nan=False))
