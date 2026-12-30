"""Two shared fractions of absorbed optical energy converted to local heat."""
from fractions import Fraction
from itertools import combinations
from math import inf, isfinite, nextafter


def _number(x):
    if type(x) not in (int,float) or not isfinite(x) or x<0:
        raise ValueError("expected finite nonnegative values")
    return Fraction(x)


def _outward(q, direction):
    x = float(q)
    return nextafter(x,direction*inf) if direction*(q-Fraction(x))>0 else x


def bound(case):
    """Calibrate two energy fractions on a fixed, single-layer specimen."""
    from os_photonics import session
    source = case["source"]
    groups = case["groups"]
    stack = case["stack"]
    readings = case["readings"]
    if not (isinstance(source,str) and source.strip() and len(stack["layers"])==1
            and set(stack)<={"incident_n","substrate_n","angle_deg","layers"}
            and isinstance(groups,list) and all(type(i) is int for i in groups)
            and set(groups)=={0,1} and len(groups)==len(
                stack["layers"][0]["oriented_lorentz"]["terms"])
            and isinstance(readings,list) and len(readings)<=24):
        raise ValueError("expected a single oriented layer with two labeled groups")
    target = case["target"]
    if set(target)!={"incident_W","wavelength_nm"}:
        raise ValueError("target is held out, supply only incident_W and wavelength_nm")
    planes = [(1,0,1),(-1,0,0),(0,1,1),(0,-1,0)]
    evidence = []
    with session() as run:
        for index,row in enumerate([*readings,target]):
            power = _number(row["incident_W"])
            if power<=0:
                raise ValueError("positive normal incident power required")
            drive = dict(source=source,jones=case["jones"],integral=True,
                         oscillator_integrals=True,intervals=8)
            out = run(dict(stack,task="oblique",wavelength_nm=row["wavelength_nm"],
                           excitation=drive))["result"]["profile"]["layers"][0]
            if abs(out["partition_error"])>1e-10 or abs(out["volume_A"]-out["A"])>1e-9:
                raise ValueError("unresolved power accounting")
            parts = [_number(v)*power for v in out["oscillator_A"]]
            a,b = [sum((p for p,j in zip(parts,groups) if j==k),Fraction())
                   for k in range(2)]
            evidence.append(dict(wavelength_nm=row["wavelength_nm"],
                                 absorption_W=[float(a),float(b)]))
            if index==len(readings):
                break
            if row.get("saturated") is not False:
                return dict(status="unresolved",reason="unknown or saturated heat observation")
            low,high = map(_number,row["heat_W"])
            if low>high:
                raise ValueError("reversed heat interval")
            planes.extend([(a,b,high),(-a,-b,-low)])

    # A bounded intersection of closed halfplanes has a vertex even
    # when it reduces to a segment or a point. Use exact binary inputs.
    planes = [tuple(map(Fraction,row)) for row in planes]
    feasible = []
    for (u,v,w),(r,s,t) in combinations(planes,2):
        det = u*s-v*r
        if det:
            x,y = (w*s-v*t)/det,(u*t-w*r)/det
            if all(i*x+j*y<=k for i,j,k in planes):
                feasible.append((a*x+b*y,x,y))
    context = dict(source=source,group_absorption=evidence)
    if not feasible:
        return dict(status="incompatible",**context)
    lo,hi = min(feasible),max(feasible)
    return dict(status="bounded",**context,
                heat_W=[_outward(lo[0],-1),_outward(hi[0],1)],
                fractions_at_limits=[[float(x),float(y)] for _,x,y in (lo,hi)],
                other_W=[_outward(a+b-hi[0],-1),_outward(a+b-lo[0],1)])


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(bound(json.load(sys.stdin)),allow_nan=False))
