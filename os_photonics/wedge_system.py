"""Joint receiver limits across a continuous shared round-trip coherence."""
import json
import sys
from math import isfinite


from .wedge import _records, np


def _enclose(coeff, nodes):
    """Bound a polynomial on each panel by its chord and a curvature cap."""
    values = np.polynomial.polynomial.polyval(nodes,coeff)
    j = np.arange(2,len(coeff))
    curvature = np.sum(abs(coeff[2:])*j*(j-1)*nodes[-1]**(j-2))
    error = curvature*np.diff(nodes)**2/8
    return (np.minimum(values[:-1],values[1:])-error,
            np.maximum(values[:-1],values[1:])+error,values)


def _runs(nodes, mask):
    start = np.flatnonzero(mask & ~np.r_[False,mask[:-1]])
    stop = np.flatnonzero(mask & ~np.r_[mask[1:],False])
    return [[float(nodes[i]),float(nodes[j+1])] for i,j in zip(start,stop)]


def bin_weights(*, wavelengths_nm, bin_nm, source, offsets_nm, rows):
    """Integrate a calibrated W/W/nm line response into one detector bin."""
    from bisect import bisect_left
    from math import fsum

    low, high = bin_nm
    def increasing(axis):
        return all(map(isfinite,axis)) and all(a<b for a,b in zip(axis,axis[1:]))
    if (not isinstance(source,str) or not source.strip() or not 0<low<high
            or not isfinite(high) or len(offsets_nm)<2 or not increasing(offsets_nm)
            or not rows or not wavelengths_nm):
        raise ValueError("expected calibration source, positive bin and ordered offset knots")
    nodes = [r["wavelength_nm"] for r in rows]
    if not increasing(nodes) or nodes[0]<=0:
        raise ValueError("expected increasing positive calibration wavelengths")

    def area(density, left, right):
        parts = []
        for a,b,u,v in zip(offsets_nm,offsets_nm[1:],density,density[1:]):
            l,h = max(a,left),min(b,right)
            if h>l:
                t = ((l-a)+(h-a))/(2*(b-a))
                parts.append((h-l)*((1-t)*u+t*v))
        return fsum(parts)

    densities = [r["response_per_nm"] for r in rows]
    for y in densities:
        if (len(y)!=len(offsets_nm) or not all(isfinite(d) and d>=0 for d in y)
                or area(y,offsets_nm[0],offsets_nm[-1])>1):
            raise ValueError("expected passive absolute line response on all offsets")
    weights = []
    for wave in wavelengths_nm:
        if not isfinite(wave) or wave<=0:
            raise ValueError("expected positive true wavelength")
        if wave<nodes[0] or wave>nodes[-1]:
            weights.append(None)
            continue
        j = bisect_left(nodes,wave)
        density = densities[j]
        if wave!=nodes[j]:
            t = (wave-nodes[j-1])/(nodes[j]-nodes[j-1])
            density = [(1-t)*u+t*v for u,v in zip(densities[j-1],density)]
        weights.append(area(density,low-wave,high-wave))
    return weights


def solve(*, plate, coherence_range, channels, panels=128):
    """Check every coherence and retain intervals of joint feasibility."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    lo, hi = coherence_range
    if (not 0<=lo<hi<=1 or not channels or type(panels)!=int or not 1<=panels<=4096
            or "coherence" in plate):
        raise ValueError("expected nonempty coherence interval, channels and 1..4096 panels")
    nodes = np.linspace(lo,hi,panels+1)
    records, media = _records(**plate,coherence=None)
    passed = np.ones(panels,dtype=bool)
    rejected = np.zeros(panels,dtype=bool)
    feasible = np.ones(panels+1,dtype=bool)
    results = {}
    for channel in channels:
        name, port = channel["id"], channel["port"]
        if "response" in channel or "bin_nm" in channel:
            if "weights" in channel or "response" not in channel or "bin_nm" not in channel:
                raise ValueError("provide either weights or response and bin_nm")
            weights = bin_weights(wavelengths_nm=[m["wavelength_nm"] for m in media],
                                  bin_nm=channel["bin_nm"], **channel["response"])
        else:
            weights = channel["weights"]
        limits = [channel[k] for k in ("min_W","max_W") if k in channel]
        low, high = channel.get("min_W",-np.inf),channel.get("max_W",np.inf)
        if (not isinstance(name,str) or not name.strip() or name in results
                or port not in ("R","T") or len(weights)!=len(records)
                or not all(v is None or 0<=v<=1 for v in weights)
                or not limits or not all(map(isfinite,limits)) or low>high):
            raise ValueError("expected unique channel, R/T, beam efficiencies and watt limits")
        missing = [j for j,v in enumerate(weights) if v is None]
        if missing:
            passed[:] = feasible[:] = False
            results[name] = dict(status="unknown",missing_beams=missing,weights=weights)
            continue
        data = records[:,:,int(port=="T"),:]
        coeff = np.array(weights) @ data[:,0]
        lower, upper, values = _enclose(coeff,nodes)
        # Bound absolute differences before combining beams or diagnostics.
        changes = []
        for field in range(1,data.shape[1]):
            total = np.zeros(panels)
            for weight,row in zip(weights,data):
                a,b,_ = _enclose(row[field],nodes)
                total += weight*np.maximum(abs(a),abs(b))
            changes.append(total)
        resolved = sum(changes) <= plate["atol_W"]
        good = resolved & (lower>=low) & (upper<=high)
        bad = resolved & ((upper<low)|(lower>high))
        passed &= good
        rejected |= bad
        checked = np.r_[resolved,False] | np.r_[False,resolved]
        violates = (values<low)|(values>high)
        feasible &= checked & ~violates
        failures = np.flatnonzero(checked & violates)
        witness = None
        if len(failures):
            i = failures[0]
            witness = dict(coherence=float(nodes[i]),power_W=float(values[i]))
        results[name] = dict(status="fail" if witness else "pass" if good.all() else "unresolved",
                             weights=weights,coefficients_W=coeff.tolist(),range_W=[float(lower.min()),float(upper.max())],
                             grid_change_cap_W=float(changes[0].max()),
                             order_change_cap_W=float(changes[1].max()),
                             pass_panels=_runs(nodes,good),fail_panels=_runs(nodes,bad),
                             unchecked=_runs(nodes,~resolved),violation=witness)
        if len(changes)>2:
            results[name].update(front_window_change_cap_W=float(changes[2].max()),
                                 rear_window_change_cap_W=float(changes[3].max()))
    states = {r["status"] for r in results.values()}
    status = next(s for s in ("fail","unknown","unresolved","pass") if s in states)
    return dict(source=plate["source"],media_by_beam=media,status=status,channels=results,
                coherence_range=coherence_range,panels=panels,
                joint_pass=_runs(nodes,passed),joint_fail=_runs(nodes,rejected),
                joint_undecided=_runs(nodes,~(passed|rejected)),
                feasible_witness=float(nodes[feasible][0]) if feasible.any() else None)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
