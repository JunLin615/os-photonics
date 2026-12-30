"""Read the synthetic slit search without importing the optical engine."""
import argparse
import json
import math


def _number(value):
    if type(value) not in (float,int) or not math.isfinite(value):
        raise ValueError("finite number required")
    return value


def _maximum(a, b, e, lo, hi):
    def value(x):
        return (1-x)*a+x*b+4*e*x*(1-x)
    points = [lo,hi]
    if e>0 and abs(b-a)<4*e:
        points.append(max(lo,min(hi,.5+(b-a)/e/8)))
    return _number(max(map(value,points)))


def read_transfer(search, interval_nm, recipient=None, extra_W=0.):
    """Bound pump minus 0.1 signal for one transfer with bounded added error."""
    lo,hi = map(_number,interval_nm)
    if _number(extra_W)<0 or not 0<=lo<=hi:
        raise ValueError("negative uncertainty or invalid thickness interval")
    report = search["restart"]
    data = report["redistribution"]
    if data["status"]!="sampled":
        return dict(status="unresolved",reason="missing_sampled_transfer")
    source = search["source"]
    if not isinstance(source,str) or not source.strip():
        raise ValueError("missing provenance")
    device = report["device"]
    layers = device["layers"]
    donor = data["donor"]
    total = _number(data["amount_nm"])
    if type(donor) is not int or not 0<=donor<len(layers) or total<=0:
        raise ValueError("invalid donor or thickness")
    if recipient is not None and (type(recipient) is not int or recipient==donor or
                                  not 0<=recipient<len(layers)):
        raise ValueError("invalid recipient")
    if hi>total:
        return dict(status="unresolved",reason="outside_transfer")
    steps,ends,errors = data["steps"],data["cost_W"],data["error_W"]
    if not steps or len(steps)!=len(ends) or len(steps)!=len(errors):
        raise ValueError("unaligned response arrays")
    condition = report["challenge"]["original"]
    start = _number(data["nominal_W"])
    if not math.isclose(start,_number(condition["baseline"]),abs_tol=1e-17,rel_tol=0):
        raise ValueError("different starting cost")
    ranges,seen = [],set()
    for step,stop,e in zip(steps,ends,errors):
        target = step["partner"]
        i = target["layer"]
        if (type(i) is not int or not 0<=i<len(layers) or i==donor or i in seen
                or step["layer"]!=donor or step["delta_nm"]!=-total or target["delta_nm"]!=total
                or layers[i]["material_id"]!=layers[donor]["material_id"]
                or layers[i]["n"]!=layers[donor]["n"]):
            raise ValueError("inconsistent redistribution")
        seen.add(i)
        if recipient is not None and i!=recipient:
            continue
        if e is None and not lo==hi==total and hi!=0:
            return dict(status="unresolved",reason="unknown_curvature",recipient=i)
        e = 0. if e is None else _number(e)
        if e<0:
            raise ValueError("negative error")
        stop = _number(stop)
        x,y = lo/total,hi/total
        lower = -_maximum(-start,-stop,e,x,y)-extra_W
        upper = _maximum(start,stop,e,x,y)+extra_W
        ranges.append(dict(recipient=i,cost_W=[_number(lower),_number(upper)]))
    if not ranges:
        return dict(status="unresolved",reason="unlisted_recipient")
    upper = max(r["cost_W"][1] for r in ranges)
    lower = min(r["cost_W"][0] for r in ranges)
    return dict(source=source,angle_deg=condition["angle_deg"],signal_nm=condition["signal_nm"],
                donor=donor,interval_nm=interval_nm,extra_W=extra_W,ranges=ranges,
                status="within" if upper<=0 else "exceeds" if lower>0 else "unresolved")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file")
    parser.add_argument("interval_nm",type=float,nargs=2)
    parser.add_argument("--recipient",type=int)
    parser.add_argument("--extra-W",type=float,default=0.)
    args = parser.parse_args()
    with open(args.file,encoding="utf8") as stream:
        print(json.dumps(read_transfer(json.load(stream),args.interval_nm,args.recipient,
                                       args.extra_W),allow_nan=False))
