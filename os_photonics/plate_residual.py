"""Cross a plate coherence assumption, material substitution and sampling change."""
from itertools import product,islice
from math import fsum,isfinite
import json
import sys

from . import session
from .spectra import read_spectrum


def _profile(response,instrument):
    from .coating_manifest import _rows,_digest
    if (set(response)!={"source","kind","instrument","text"}
            or response["instrument"]!=instrument or not isinstance(response["source"],str)
            or not response["source"].strip() or response["kind"] not in ("synthetic","measured","fitted")):
        raise ValueError("require a sourced response for the holdout instrument")
    entries = {}
    for line,row in _rows(response["text"],"wavelength_bin,angle_bin,weight"):
        index = int(row["wavelength_bin"]),int(row["angle_bin"])
        weight = float(row["weight"])
        if index in entries or min(index)<0 or not isfinite(weight) or weight<0:
            raise ValueError(f"invalid response bin on line {line}")
        entries[index] = weight
    if not entries or not max(entries.values()):
        raise ValueError("empty response")
    nw,na = [max(axis)+1 for axis in zip(*entries)]
    if nw*na!=len(entries):
        raise ValueError("include every response bin, including zeros")
    total = fsum(entries.values())
    return nw,na,{k:w/total for k,w in entries.items()},_digest(response["text"])


def solve(*,plate,materials,metadata,holdout_csv,width_nm,width_deg,grids,response=None,batch_size=128):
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

    if type(batch_size)!=int or batch_size<=0:
        raise ValueError("give positive kernel batch_size")
    extra = {}
    bins_w,bins_a = 1,1
    if response is not None:
        bins_w,bins_a,profile,digest = _profile(response,metadata["instrument"])
        if width_nm==0 and bins_w>1 or width_deg==0 and bins_a>1:
            raise ValueError("zero width needs a single bin")
        extra["response"] = dict(response,sha256=digest,shape=[bins_w,bins_a])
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
        polarizations = "sp" if pol=="unpolarized" else [pol]
        points = product(enumerate(samples(row["wavelength_nm"],width_nm,nw*bins_w)),
                         enumerate(samples(row["angle_deg"],width_deg,na*bins_a)),polarizations)
        sums = [[[],[]] for _ in range(2 if response is not None else 1)]
        per_bin = nw*na*len(polarizations)
        while chunk := list(islice(points,batch_size)):
            jobs = [dict(task="select",paths=[["R"],["T"]],echo=False,id=str(i),
                         request=dict(device,task="backside",wavelength_nm=w,angle_deg=a,polarization=p))
                    for i,((_,w),(_,a),p) in enumerate(chunk)]
            replies = run(jobs)
            for calibrated,pair in enumerate(sums):
                weights = [profile[i//nw,j//na] if calibrated else 1/(bins_w*bins_a)
                           for (i,_),(j,_),_ in chunk]
                for i,parts in enumerate(pair):
                    parts.append(fsum(r["selected"][i]["value"]*weight for r,weight in zip(replies,weights)))
        return [{q:fsum(parts)/per_bin for q,parts in zip("RT",pair)} for pair in sums]

    comparisons = []
    axes = ("coherence","quadrature","material")
    if response is not None:
        axes += ("response",)
    count = 1<<len(axes)
    labels = ["+".join(k for i,k in enumerate(axes) if m&(1<<i)) or "baseline" for m in range(count)]
    with session() as run:
        for row in table["rows"]:
            if row["wavelength_nm"]<=width_nm/2 or abs(row["angle_deg"])+width_deg/2>=90:
                raise ValueError("instrument window extends outside positive wavelengths or valid angles")
            pairs = [predict(run,row,m) for m in range(8)]
            predictions = [r for group in zip(*pairs) for r in group]
            for q in "RT":
                if q not in row:
                    continue
                values = [r[q] for r in predictions]
                effects = values.copy()
                for bit in (1<<k for k in range(len(axes))):
                    for m in range(count):
                        if m&bit:
                            effects[m] -= effects[m^bit]
                residual = values[-1]-row[q]
                radius = row["abs_error_"+q]
                comparisons.append(dict(line=row["line"],quantity=q,predictions=dict(zip(labels,values)),
                    effects=dict(zip(labels[1:],effects[1:])),residual=residual,
                    residual_range=[residual-radius,residual+radius],
                    status="consistent" if abs(residual)<=radius else "outside"))
    return dict(status="computed",holdout=table,plate=plate,materials=materials,grids=grids,
                width_nm=width_nm,width_deg=width_deg,comparisons=comparisons,**extra)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
