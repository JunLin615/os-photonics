"""Common trigger uncertainty on full-depth Lorentz damping."""
from math import fsum, isfinite
from os_photonics import solve


def bounds(pulse, *, windows_fs, offset_fs, panels, clock_source):
    """Enclose the sum over nonoverlapping windows translated together."""
    if (not isinstance(clock_source,str) or not clock_source.strip()
            or type(panels) is not int or panels<1 or not windows_fs
            or (3*panels+1)*len(windows_fs)>128
            or "substrate_gates_fs" in pulse or pulse.get("task")!="polarpulse"):
        raise ValueError("supply clock provenance, a polarpulse without substrate gates and a small panel count")
    for pair in [offset_fs,*windows_fs]:
        if len(pair)!=2 or any(type(x) not in (float,int) or not isfinite(x) for x in pair):
            raise ValueError("expected finite endpoint pairs in fs")
    lo,hi = offset_fs
    if (lo>hi or any(a>=b for a,b in windows_fs)
            or any(r[1]>s[0] for r,s in zip(windows_fs,windows_fs[1:]))):
        raise ValueError("require ordered clock bounds and nonoverlapping windows")
    gates = []

    def add(left,right):
        ids = []
        for a,b in windows_fs:
            if a+left<b+right:
                ids.append(len(gates))
                gates.append([a+left,b+right])
        return ids

    knots = [lo+(hi-lo)*(i/panels) for i in range(panels)]+[hi]
    exact = [add(x,x) for x in knots]
    pairs = [(add(v,u),add(u,v)) for u,v in zip(knots,knots[1:])]
    result = solve(dict(pulse,substrate_gates_fs=gates))["result"]
    values = result["substrate_depth"]["gates"]
    base = dict(clock_source=clock_source,offset_fs=offset_fs,windows_fs=windows_fs,panels=panels)
    if result["warnings"] or any(row["status"]!="integrated" for row in values):
        return dict(base,status="unresolved",warnings=result["warnings"],
                    gate_status=sorted({row["status"] for row in values}))

    def energy(ids):
        return fsum(values[j]["dissipated_J_m"] for j in ids)

    observed = [(energy(ids),x) for x,ids in zip(knots,exact)]
    low = min(energy(inner) for inner,_ in pairs)
    high = max(energy(outer) for _,outer in pairs)
    # Keep a numerical allowance for almost-dark strips between shutters.
    pad = 1e-12*result["incident"]["energy_J_m"]*len(windows_fs)
    low,high = max(0.,low-pad),high+pad
    if not 0<=low<=min(observed)[0]<=max(observed)[0]<=high:
        return dict(base,status="unresolved",warnings=["numerical_order"])
    return dict(base,status="bounded",numerical_pad_J_m=pad,range_J_m=[low,high],
                samples=[dict(offset_fs=x,loss_J_m=v) for v,x in observed])


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(bounds(**json.load(sys.stdin)),allow_nan=False))
