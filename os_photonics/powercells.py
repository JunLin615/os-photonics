"""Standalone reader for incoherent, front-illuminated film power intervals."""
import json
import math
import sys


def number(x):
    return type(x) in (int, float) and math.isfinite(x)


def interval(x):
    if not isinstance(x, (list, tuple)) or len(x)!=2 or not all(map(number,x)) or x[0]>x[1]:
        raise ValueError("expected ordered finite pair")
    return x


def support(box, weights):
    """Optimize a linear merit over intersecting box and unit power simplex."""
    if set(box)!=set("RTA") or any(not 0<=interval(b)[0]<=b[1]<=1 for b in box.values()):
        raise ValueError("expected passive R,T,A intervals")
    lower = math.fsum(b[0] for b in box.values())
    upper = math.fsum(b[1] for b in box.values())
    if lower>1+1e-12 or upper<1-1e-12:
        raise ValueError("no conservative power partition")

    def extreme(high):
        left = max(0.,1-lower)
        values = {q:b[0] for q,b in box.items()}
        for q in sorted(box,key=weights.get,reverse=high):
            take = min(left,box[q][1]-values[q])
            values[q] += take
            left -= take
        return math.fsum(weights[q]*values[q] for q in box)
    return [extreme(False),extreme(True)]


def read(table, rays, weights=None):
    """Compute separate marginal bounds and a signed weighted sum in W."""
    if table.get("format")!="front-film-rta-1" or not table.get("source") or not table.get("cells"):
        raise ValueError("expected sourced front-film table")
    weights = {"R":0,"T":1,"A":1} if weights is None else weights
    if set(weights)!=set("RTA") or not all(map(number,weights.values())):
        raise ValueError("expected three dimensionless merit weights")
    if not isinstance(rays,list) or not rays:
        raise ValueError("supply incoherent rays")
    for c in table["cells"]:
        if c["polarization"] not in ("s","p") or interval(c["range_nm"])[0]<=0 or not (
                -90<interval(c["angle_range_deg"])[0]<=c["angle_range_deg"][1]<90):
            raise ValueError("invalid cell domain")
        support(c["box"],weights)
    objectives = {q:{x:int(x==q) for x in "RTA"} for q in "RTA"}
    objectives["merit"] = weights
    result = {q+"_W":[0.,0.] for q in objectives}
    missing = []
    for j,ray in enumerate(rays):
        if set(ray)!={"wavelength_nm","angle_deg","polarization","power_W"}:
            raise ValueError("expected wavelength_nm, angle_deg, polarization and power_W")
        w,a,p = ray["wavelength_nm"],ray["angle_deg"],ray["power_W"]
        pol = ray["polarization"]
        if not all(map(number,(w,a,p))) or w<=0 or abs(a)>=90 or p<0 or pol not in ("s","p","unknown"):
            raise ValueError("invalid ray")
        boxes = []
        for state in ("sp" if pol=="unknown" else pol):
            hits = [c["box"] for c in table["cells"] if c["polarization"]==state and
                    c["range_nm"][0]<=w<=c["range_nm"][1] and c["angle_range_deg"][0]<=a<=c["angle_range_deg"][1]]
            if not hits:
                missing.append(j)
                boxes = [{q:[0,1] for q in "RTA"}]
                break
            boxes.extend(hits)
        for name,coeff in objectives.items():
            values = [support(box,coeff) for box in boxes]
            bounds = result[name+"_W"]
            bounds[0] += p*min(x[0] for x in values)
            bounds[1] += p*max(x[1] for x in values)
    return dict(result,source=table["source"],weights=weights,uncovered=missing,
                incident_W=math.fsum(r["power_W"] for r in rays),
                uncovered_W=math.fsum(rays[i]["power_W"] for i in missing))


def build(source, stack, bands_nm, angles_deg, *, max_intervals=64, tolerance=.001, **process):
    """Export pointwise hulls over explicit wavelength and angle rectangles."""
    from os_photonics import session
    if not isinstance(source,str) or not source.strip() or not bands_nm or not angles_deg:
        raise ValueError("supply model provenance and nonempty axes")
    if set(process)-{"scale_range","layer_radius_nm","index_error"}:
        raise ValueError("use a single common film process domain")
    cells = []
    with session() as run:
        for angles in angles_deg:
            for band in bands_nm:
                for pol in "sp":
                    query = dict(task="bandbound",method="taylor",stack=stack,range_nm=band,
                                 angle_deg=sum(interval(angles))/2,angle_range_deg=angles,
                                 polarization=pol,max_intervals=max_intervals,tolerance=tolerance,**process)
                    box, evidence = {}, {}
                    for q in "RTA":
                        r = run(dict(query,quantity=q))["result"]
                        panels = r["intervals"]
                        box[q] = [min(x["min"] for x in panels),max(x["max"] for x in panels)]
                        evidence[q] = dict(panels=len(panels),integral_status=r["status"])
                    cells.append(dict(range_nm=band,angle_range_deg=angles,polarization=pol,
                                      box=box,evidence=evidence))
    return dict(format="front-film-rta-1",source=source,method="taylor",stack=stack,
                process=process,max_intervals=max_intervals,tolerance=tolerance,cells=cells)


if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as stream:
        print(json.dumps(read(json.load(stream),**json.load(sys.stdin)),allow_nan=False))
