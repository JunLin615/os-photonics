"""Synthesize physical layer thicknesses from optical phase recipes."""
import cmath
import json
from math import radians, sin
import sys

from . import solve as kernel
from .finite_aperture import _number


def solve(*, source, stack, materials, recipes, targets, scenarios, tick_nm=None, receiver=None, bands=None):
    """Generate stacks, compare all process cases and optionally score a separate receiver."""
    if ("layers" in stack or not materials or not recipes or
            (tick_nm is not None and (not _number(tick_nm) or tick_nm<=0))):
        raise ValueError("supply bare front, materials, recipes and optional positive thickness tick")
    candidates, details = [], []
    requests = []
    for recipe in recipes:
        if set(recipe)!={"id","wavelength_nm","angle_deg","quarters"} or not recipe["quarters"]:
            raise ValueError("expected recipe id, wavelength_nm, angle_deg and quarters")
        w,angle = recipe["wavelength_nm"],recipe["angle_deg"]
        if not _number(w) or w<=0 or not _number(angle) or abs(angle)>=90:
            raise ValueError("expected positive wavelength and propagating incidence")
        indices = [stack.get("incident_n",1)]
        for label,q in recipe["quarters"]:
            if label not in materials or not _number(q) or q<=0:
                raise ValueError("expected material and positive quarter-wave multiple")
            indices.append(materials[label]["n"])
        requests.extend(dict(task="materials",material=m,wavelengths_nm=[w]) for m in indices)
    samples = iter(r["result"]["samples"][0]["index"] for r in kernel(requests))
    for recipe in recipes:
        n,k = next(samples)
        if k or n<=0:
            raise ValueError("require transparent incident medium")
        transverse = n*sin(radians(recipe["angle_deg"]))
        layers, thicknesses = [], []
        for label,q in recipe["quarters"]:
            n,k = next(samples)
            if k<0 or n<=0 or (not k and n<=abs(transverse)):
                raise ValueError("phase recipe requires passive propagating layers at design wavelength")
            raw = q*recipe["wavelength_nm"]/(4*cmath.sqrt(complex(n,k)**2-transverse**2).real)
            d = raw if tick_nm is None else tick_nm*round(raw/tick_nm)
            if d<=0:
                raise ValueError("thickness tick erased a layer")
            material = materials[label]
            if set(material)!={"n","bounds_nm"}:
                raise ValueError("supply material n and bounds_nm")
            layers.append(dict(material,material_id=label,thickness_nm=d))
            thicknesses.append(raw)
        details.append(dict(recipe=recipe,ideal_nm=thicknesses))
        candidates.append(dict(id=recipe["id"],stack=dict(stack,layers=layers)))
    design = kernel(dict(task="design",source=source,candidates=candidates,targets=targets,
                         scenarios=scenarios,export_cases=True))
    result = dict(status="evaluated" if design["result"]["products"] else "no_products",
                  source=source,tick_nm=tick_nm,details=details,design=design)
    if bands is not None:
        from .film_accept import check
        if not bands or len({b["id"] for b in bands})!=len(bands):
            raise ValueError("supply uniquely named continuous bands")
        result["continuous"] = [dict(id=p["id"],checks=[check(p["stack"],**b) for b in bands])
                                for p in design["result"]["products"]]
    if receiver is not None:
        if "candidates" in receiver or "task" in receiver:
            raise ValueError("receiver uses exported products")
        products = design["result"]["products"]
        result["batch"] = (kernel(dict(receiver,task="coating_batch",candidates=products))
                           if products else dict(result=dict(status="no_products")))
    return result


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
