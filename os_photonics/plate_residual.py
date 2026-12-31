"""Cross a plate coherence assumption, material substitution and sampling change."""
from itertools import product
from math import fsum,isfinite
import json
import sys

from . import session
from .spectra import read_spectrum


def solve(*,plate,materials,metadata,holdout_csv,width_nm,width_deg,grids):
    """Attribute a change in prediction. All choices are frozen before reading holdouts."""
    if (len(grids)!=2 or any(len(g)!=2 or any(type(n)!=int or n<1 for n in g) for g in grids)
            or any(a>b for a,b in zip(*grids)) or grids[0]==grids[1]
            or any(type(x) not in (int,float) or not isfinite(x) or x<0 for x in (width_nm,width_deg))):
        raise ValueError("give nonnegative full widths and two increasing wavelength/angle grids")
    keys = {"incident_n","substrate_n","exit_n","layers","back_layers","coherence",
            "substrate_thickness_nm","alpha_power_m_inv"}
    if set(plate)-keys or "coherence" not in plate or "substrate_thickness_nm" not in plate:
        raise ValueError("use a finite plate with fixed coherence and geometry")
    used = {layer["material_id"] for face in ("layers","back_layers") for layer in plate.get(face,[])}
    if any(set(layer)!={"material_id","thickness_nm"} for face in ("layers","back_layers")
           for layer in plate.get(face,[])):
        raise ValueError("layers need a material_id and thickness_nm")
    if len(materials)!=2 or not used or any(
            not isinstance(m["source"],str) or not m["source"].strip() or set(m["indices"])!=used
            for m in materials):
        raise ValueError("give two sourced index sets covering the same films")
    table = read_spectrum(holdout_csv.encode("utf8"),passive_bounds=True,**metadata)

    def samples(center,width,n):
        return [center+width*((i+.5)/n-.5) for i in range(n)]

    def predict(run,row,mask):
        nw,na = grids[bool(mask&2)]
        indices = materials[bool(mask&4)]["indices"]
        device = dict(plate,coherence=plate["coherence"] if mask&1 else 0)
        for face in ("layers","back_layers"):
            device[face] = [dict(n=indices[l["material_id"]],thickness_nm=l["thickness_nm"])
                            for l in plate.get(face,[])]
        pol = row["polarization"]
        jobs = [dict(task="select",paths=[["R"],["T"]],echo=False,id=str(i),
                     request=dict(device,task="backside",wavelength_nm=w,angle_deg=a,polarization=p))
                for i,(w,a,p) in enumerate(product(samples(row["wavelength_nm"],width_nm,nw),
                    samples(row["angle_deg"],width_deg,na),"sp" if pol=="unpolarized" else [pol]))]
        replies = run(jobs)
        return {q:fsum(r["selected"][i]["value"] for r in replies)/len(jobs)
                for i,q in enumerate("RT")}

    comparisons = []
    axes = ("coherence","quadrature","material")
    labels = ["+".join(k for i,k in enumerate(axes) if m&(1<<i)) or "baseline" for m in range(8)]
    with session() as run:
        for row in table["rows"]:
            if row["wavelength_nm"]<=width_nm/2 or abs(row["angle_deg"])+width_deg/2>=90:
                raise ValueError("instrument window extends outside positive wavelengths or valid angles")
            predictions = [predict(run,row,m) for m in range(8)]
            for q in "RT":
                if q not in row:
                    continue
                values = [r[q] for r in predictions]
                effects = values.copy()
                for bit in (1,2,4):
                    for m in range(8):
                        if m&bit:
                            effects[m] -= effects[m^bit]
                residual = values[-1]-row[q]
                radius = row["abs_error_"+q]
                comparisons.append(dict(line=row["line"],quantity=q,predictions=dict(zip(labels,values)),
                    effects=dict(zip(labels[1:],effects[1:])),residual=residual,
                    residual_range=[residual-radius,residual+radius],
                    status="consistent" if abs(residual)<=radius else "outside"))
    return dict(status="computed",holdout=table,plate=plate,materials=materials,grids=grids,
                width_nm=width_nm,width_deg=width_deg,comparisons=comparisons)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
