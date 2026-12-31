"""Apply an exported modal circuit to discrete lines. Standalone. Optional feedback requires NumPy."""
import argparse
from fractions import Fraction
import json
from math import fsum, isfinite
from pathlib import Path
import sys


def _number(x):
    return type(x) in (int, float) and isfinite(x)


def _vector(values, n):
    if (not isinstance(values, list) or len(values) != n
            or any(not isinstance(z, list) or len(z) != 2 or not all(map(_number, z)) for z in values)):
        raise ValueError("supply all complex channels as finite real/imaginary pairs")
    return [complex(*z) for z in values]


def _frequency(s):
    if not isinstance(s, str) or not (f := Fraction(s)) > 0:
        raise ValueError("frequency_Hz must be a positive string")
    return f


def _power(v):
    result = fsum(abs(z)**2 for z in v)
    if not isfinite(result):
        raise ValueError("unresolved power")
    return result


def _registered(report,gauges,channels,reference_planes_nm):
    """Transform the receiver's observables into one common power-wave frame."""
    n = len(channels)
    def square(rows):
        if not isinstance(rows,list) or len(rows)!=n:
            raise ValueError("expected square modal matrix")
        return [_vector(r,n) for r in rows]

    def unitary(rows,planes):
        matrix = square(rows)
        for i,row in enumerate(matrix):
            if any(z and planes[i]!=reference_planes_nm[j] for j,z in enumerate(row)):
                raise ValueError("gauge cannot move reference planes")
            for j,other in enumerate(matrix):
                residual = sum(x.conjugate()*y for x,y in zip(row,other))-(i==j)
                if not abs(residual)<=1e-12:
                    raise ValueError("require unitary modal gauge")
        return matrix

    def product(left,right):
        return [[sum(x*y for x,y in zip(r,c)) for c in zip(*right)] for r in left]

    def transform(matrix,incoming,outgoing):
        adjoint = [[z.conjugate() for z in c] for c in zip(*outgoing)]
        return [[[z.real,z.imag] for z in r] for r in
                product(adjoint,product(square(matrix),incoming))]

    if not isinstance(gauges,list):
        raise ValueError("supply a list of sourced gauges")
    maps = {}
    for entry in gauges:
        f = _frequency(entry["frequency_Hz"])
        if (f in maps or not isinstance(entry["source"],str) or not entry["source"].strip()):
            raise ValueError("distinct sourced modal gauges required")
        maps[f] = entry

    def convert(row):
        if row.get("status")!="solved":
            return row
        entry = maps.pop(_frequency(row["frequency_Hz"]),None)
        if entry is None:
            raise ValueError("supply a gauge per solved frequency")
        planes = row["reference_planes_nm"]
        if (entry["common_channels"]!=channels or entry["native_channels"]!=row["channels"] or len(set(row["channels"]))!=n
                or len(row["channels"])!=n or len(planes)!=n or len(reference_planes_nm)!=n):
            raise ValueError("gauge must identify native channels and planes")
        incoming = unitary(entry["incident"],planes)
        outgoing = unitary(entry["outgoing"],planes)
        # Deliberately project to receiver data only. Field grids stay native.
        data = dict(status="solved",frequency_Hz=row["frequency_Hz"],channels=channels,
                    reference_planes_nm=reference_planes_nm,power_unit=row["power_unit"],
                    passive=row["passive"],S=transform(row["S"],incoming,outgoing))
        if "windows" in row:
            data["windows"] = {key:dict(w,forms={k:transform(g,incoming,incoming)
                                for k,g in w["forms"].items()}) for key,w in row["windows"].items()}
        if "lead_absorption" in row:
            data["lead_absorption"] = {s:transform(g,incoming,incoming)
                                       for s,g in row["lead_absorption"].items()}
        if "other_guided" in row:
            data["other_guided"] = [dict(side=r["side"],S=[[z.real,z.imag] for z in
                                     product([_vector(r["S"],n)],incoming)[0]])
                                     for r in row["other_guided"]]
        return data

    result = {key:[convert(row) for row in report[key]] for key in ("samples","uncovered")}
    if maps:
        raise ValueError("gauge without solved frequency")
    return dict(result,basis=report["basis"],phase=report["phase"],power_unit=report["power_unit"])


def solve(*, report, source, channels, reference_planes_nm, phase, power_unit, lines, gauges=None):
    """Combine incident amplitudes coherently per line, sum powers across lines."""
    if (not isinstance(source, str) or not source.strip() or not isinstance(lines, list) or not lines
            or not isinstance(channels, list) or not channels
            or not all(isinstance(c, str) and c.strip() for c in channels) or len(set(channels)) != len(channels)
            or not isinstance(reference_planes_nm, list) or len(reference_planes_nm) != len(channels)
            or not all(map(_number, reference_planes_nm))):
        raise ValueError("require a source, ordered channels and planes, and nonempty lines")
    if (report["basis"] != "orthogonal_power_waves" or phase != "exp(-iwt)" or report["phase"] != phase
            or power_unit not in ("W", "W/m") or power_unit != report["power_unit"]):
        raise ValueError("need matched exp(-iwt) orthogonal power-wave basis and units")
    n = len(channels)
    if gauges is not None:
        report = _registered(report,gauges,channels,reference_planes_nm)
        native = {_frequency(item["frequency_Hz"]):item["incident"] for item in gauges}
    mapping = {}
    for row in report["samples"] + report["uncovered"]:
        f = _frequency(row["frequency_Hz"])
        if f in mapping:
            raise ValueError("duplicate response frequency")
        mapping[f] = row
        if row.get("status") == "solved" and (row["channels"] != channels
                or row["reference_planes_nm"] != reference_planes_nm or row["power_unit"] != power_unit):
            raise ValueError("response channels, reference planes or power units differ")

    records, powers, missing = [], [], []
    specs = None
    seen = set()
    for line in lines:
        f = _frequency(line["frequency_Hz"])
        if f in seen:
            raise ValueError("combine coherent amplitudes before supplying each frequency")
        seen.add(f)
        a = _vector(line["incident"], n)
        incident = _power(a)
        if not incident:
            raise ValueError("require positive power per line")
        rec = dict(frequency_Hz=str(f), incident_power=incident)
        row = mapping.get(f)
        if row is None or row.get("status") != "solved":
            reason = "not_sampled" if row is None else row.get("status", "uncovered")
            rec.update(status=reason, outgoing=None, outgoing_power=None, evidence=row)
            missing.append(incident)
        else:
            if gauges is not None:
                u = [sum(x*y for x,y in zip(_vector(r,n),a)) for r in native[f]]
                rec["native_incident"] = [[z.real,z.imag] for z in u]
            s = row["S"]
            if not isinstance(s, list) or len(s) != n:
                raise ValueError("need a square scattering matrix")
            b = [sum(z*v for z, v in zip(_vector(r, n), a)) for r in s]
            by_channel = [_power([v]) for v in b]
            powers.append(by_channel)
            rec.update(status="computed", outgoing=[[v.real, v.imag] for v in b],
                       outgoing_power=by_channel, passive=row["passive"])
            if "windows" in row:
                if power_unit!="W":
                    raise ValueError("window forms require watts")
                current = {key:w["spec"] for key,w in row["windows"].items()}
                if specs is not None and specs!=current:
                    raise ValueError("window geometry differs between frequencies")
                specs = current
                rec["windows_W"] = {key:{k:_quadratic(g,a) for k,g in w["forms"].items()}
                                    for key,w in row["windows"].items()}
            if "lead_absorption" in row:
                rec["lead_absorbed_W"] = {s:_quadratic(g,a) for s,g in row["lead_absorption"].items()}
            if "other_guided" in row:
                rec["other_guided_W"] = {side:fsum(_power([sum(x*y for x,y in zip(_vector(r["S"],n),a))])
                    for r in row["other_guided"] if r["side"]==side) for side in ("left","right")}
        records.append(rec)

    total = fsum(r["incident_power"] for r in records)
    subtotal = [fsum(col) for col in zip(*powers)] if powers else None
    observations = {}
    if specs is not None:
        sampled = [r["windows_W"] for r in records if "windows_W" in r]
        sums = {key:{name:fsum(row[key][name] for row in sampled)
                     for name in sampled[0][key]} for key in specs}
        observations.update(window_specs=specs,covered_windows_W=sums,
                            windows_W=sums if len(sampled)==len(records) else None)
    return dict(**observations,status="uncovered" if not powers else "partial" if missing else "computed",
                source=source, channels=channels, reference_planes_nm=reference_planes_nm,
                power_unit=power_unit, phase=phase, lines=records, incident_power=total,
                uncovered_incident_power=fsum(missing), covered_output_power=subtotal,
                output_power=None if missing else subtotal,
                **({"gauges":gauges} if gauges is not None else {}))



def _phase_powers(report,drive,mode,windows,beat,anchor):
    """Bound finite Fourier sums over a common continuous calibration variable."""
    from cmath import phase
    from math import ceil, cos, floor, pi
    n = len(mode)
    if (set(anchor)!={"source","range_rad","incident","outgoing","parts"}
            or not isinstance(anchor["source"],str) or not anchor["source"].strip()
            or any(len(anchor[k])!=n or not all(map(_number,anchor[k])) for k in ("incident","outgoing"))
            or type(anchor["parts"]) is not int or anchor["parts"]<1 or drive.get("gauges") is not None):
        raise ValueError("supply sourced phase slopes on registered channels and positive parts")
    lo,hi = anchor["range_rad"]
    if not _number(lo) or not _number(hi) or lo>hi:
        raise ValueError("invalid anchor phase interval")
    matrices = {_frequency(row["frequency_Hz"]):row["S"] for row in report["samples"]+report["uncovered"]
                if row.get("status")=="solved"}
    terms = {}
    for line in drive["lines"]:
        f = _frequency(line["frequency_Hz"])
        a = _vector(line["incident"],n)
        for j,row in enumerate(matrices[f]):
            for k,s in enumerate(_vector(row,n)):
                slope = Fraction(anchor["incident"][k])-Fraction(anchor["outgoing"][j])
                value = mode[j].conjugate()*s*a[k]
                if value:
                    terms[f,slope] = terms.get((f,slope),0j)+value

    def interval(z,slope,left,right):
        a,b = phase(z)+float(slope)*left,phase(z)+float(slope)*right
        ca,cb = cos(a),cos(b)
        low = -1 if ceil((a-pi)/(2*pi))<=floor((b-pi)/(2*pi)) else min(ca,cb)
        high = 1 if ceil(a/(2*pi))<=floor(b/(2*pi)) else max(ca,cb)
        return abs(z)*low,abs(z)*high

    result = []
    for a,b in windows:
        # Group equal phase slopes before bounding. Negative slopes are conjugates.
        coeff = {}
        for (f,u),x in terms.items():
            for (g,v),y in terms.items():
                if u>=v:
                    coeff[u-v] = coeff.get(u-v,0j)+x*y.conjugate()*beat(f-g,a,b)
        base = coeff.pop(0,0j).real
        low,high = float("inf"),0.
        left = lo
        for i in range(1,anchor["parts"]+1):
            right = hi if i==anchor["parts"] else lo+(hi-lo)*i/anchor["parts"]
            bounds = [interval(2*z,d,left,right) for d,z in coeff.items()]
            low = min(low,base+fsum(l for l,h in bounds))
            high = max(high,base+fsum(h for l,h in bounds))
            left = right
        result.append([max(0.,low),high])
    return result


def _mix_powers(report,drive,mode,windows,beat,anchor):
    """Finite multivariate Fourier expansion of ordered channel rotations."""
    from itertools import product
    from cmath import exp, phase
    from math import ceil, cos, floor, pi
    n = len(mode)
    if (set(anchor)!={"source","axes","rotations"} or not isinstance(anchor["source"],str)
            or not anchor["source"].strip() or not anchor["axes"] or not anchor["rotations"]
            or drive.get("gauges") is not None):
        raise ValueError("supply sourced axes and rotations in registered coordinates")
    axes = anchor["axes"]
    for axis in axes:
        if (set(axis)!={"range_rad","parts"} or type(axis["parts"]) is not int or axis["parts"]<1
                or len(axis["range_rad"])!=2 or not all(map(_number,axis["range_rad"]))
                or axis["range_rad"][0]>axis["range_rad"][1]):
            raise ValueError("invalid mixing interval")
    for r in anchor["rotations"]:
        if (set(r)-{"phase_rad","phase_axis"}!={"direction","channels","axis","slope"}
                or not _number(r.get("phase_rad",0))
                or ("phase_axis" in r and (type(r["phase_axis"]) is not int
                    or not 0<=r["phase_axis"]<len(axes))) or r["direction"] not in ("incident","outgoing")
                or type(r["axis"]) is not int or not 0<=r["axis"]<len(axes)
                or len(r["channels"])!=2 or any(c not in drive["channels"] for c in r["channels"])
                or len(set(r["channels"]))!=2 or not _number(r["slope"])):
            raise ValueError("invalid rotation")
        i,j = (drive["channels"].index(c) for c in r["channels"])
        if drive["reference_planes_nm"][i]!=drive["reference_planes_nm"][j]:
            raise ValueError("mix only channels on the same reference plane")
    zero = (0,)*len(axes)

    def rotate(vector,direction):
        polys = [{zero:z} if z else {} for z in vector]
        for r in anchor["rotations"]:
            if r["direction"]!=direction:
                continue
            i,j = (drive["channels"].index(c) for c in r["channels"])
            x,y = polys[i],polys[j]
            polys[i],polys[j] = {},{}
            for k in sorted(x.keys()|y.keys()):
                a,b = x.get(k,0j),y.get(k,0j)
                for sign in (-1,1):
                    v = list(k)
                    v[r["axis"]] += sign*Fraction(r["slope"])
                    ph = exp(1j*r.get("phase_rad",0))
                    for h,z,offset in ((i,a,0),(j,b,0),(i,sign*1j*b*ph,1),
                                       (j,-sign*1j*a*ph.conjugate(),-1)):
                        if not z:
                            continue
                        shifted = v.copy()
                        if "phase_axis" in r:
                            shifted[r["phase_axis"]] += offset
                        key = tuple(shifted)
                        polys[h][key] = polys[h].get(key,0j)+z/2
        return polys

    def diff(x,y):
        return tuple(a-b for a,b in zip(x,y))

    matrices = {_frequency(row["frequency_Hz"]):row["S"] for row in report["samples"]+report["uncovered"]
                if row.get("status")=="solved"}
    detector = rotate(mode,"outgoing")
    terms = {}
    for line in drive["lines"]:
        f = _frequency(line["frequency_Hz"])
        incident = rotate(_vector(line["incident"],n),"incident")
        for j,row in enumerate(matrices[f]):
            for k,s in enumerate(_vector(row,n)):
                if s:
                    for u,x in incident[k].items():
                        for v,y in detector[j].items():
                            key = f,diff(u,v)
                            terms[key] = terms.get(key,0j)+y.conjugate()*s*x

    def bounds(z,d,box):
        a = b = phase(z)
        for slope,(left,right) in zip(d,box):
            l,h = sorted((float(slope)*left,float(slope)*right))
            a += l
            b += h
        low = -1 if ceil((a-pi)/(2*pi))<=floor((b-pi)/(2*pi)) else min(cos(a),cos(b))
        high = 1 if ceil(a/(2*pi))<=floor(b/(2*pi)) else max(cos(a),cos(b))
        return 2*abs(z)*low,2*abs(z)*high

    def segments(axis):
        l,h = axis["range_rad"]
        m = axis["parts"]
        cuts = [l]+[l+(h-l)*i/m for i in range(1,m)]+[h]
        return list(zip(cuts,cuts[1:]))

    result = []
    for a,b in windows:
        coeff = {}
        for (f,u),x in terms.items():
            for (g,v),y in terms.items():
                if u>=v:
                    key = diff(u,v)
                    coeff[key] = coeff.get(key,0j)+x*y.conjugate()*beat(f-g,a,b)
        base = coeff.pop(zero,0j).real
        low,high = float("inf"),0.
        for box in product(*map(segments,axes)):
            limits = [bounds(z,d,box) for d,z in coeff.items()]
            low = min(low,base+fsum(l for l,h in limits))
            high = max(high,base+fsum(h for l,h in limits))
        result.append([max(0.,low),high])
    return result


def gates(*,report,windows_s,analyzer,anchor_phase=None,anchor_mix=None,**drive):
    """Rectangular coherent exposures and population covariance across joint realizations."""
    from math import pi, sin, cos
    n = len(drive["channels"])
    if anchor_phase is not None and anchor_mix is not None:
        raise ValueError("choose phase or mode mixing")
    mode = _vector(analyzer,n)
    if drive["power_unit"]!="W" or not 0<_power(mode)<=1+1e-12 or not windows_s:
        raise ValueError("require watts, nonzero passive analyzer and time windows")
    for a,b in windows_s:
        if not _number(a) or not _number(b) or a>=b:
            raise ValueError("give increasing window endpoints in seconds")
    results = []
    ids = set()
    for item in report["scenarios"]:
        if item["id"] in ids or not _number(item["weight"]) or item["weight"]<=0:
            raise ValueError("give distinct scenarios with positive weights")
        ids.add(item["id"])
        rec = solve(report=item["report"],**drive)
        row = dict(id=item["id"],weight=item["weight"],receiver=rec,mean_W=None)
        results.append(row)
        if rec["status"]!="computed":
            continue
        lines = [(_frequency(r["frequency_Hz"]),sum(x.conjugate()*y for x,y in
                 zip(mode,_vector(r["outgoing"],n)))) for r in rec["lines"]]
        def beat(df,a,b):
            # Reduce phase in cycles before evaluating, even at large time offsets.
            span = df*(Fraction(b)-Fraction(a))
            angle = 2*pi*float((df*Fraction(a)+span/2)%1)
            sinc = sin(pi*float(span%2))/(pi*float(span)) if span else 1.
            return complex(cos(angle),-sin(angle))*sinc
        row["mean_W"] = [fsum((z*v.conjugate()*beat(f-g,a,b)).real
                              for f,z in lines for g,v in lines) for a,b in windows_s]
        if anchor_mix is not None:
            row["mix_bounds_W"] = _mix_powers(item["report"],drive,mode,windows_s,beat,anchor_mix)
        if anchor_phase is not None:
            row["phase_bounds_W"] = _phase_powers(item["report"],drive,mode,windows_s,beat,anchor_phase)
    if not results:
        raise ValueError("empty ensemble")
    out = dict(windows_s=windows_s,analyzer=analyzer,scenarios=results)
    if any(r["mean_W"] is None for r in results):
        return dict(out,status="unresolved")
    total = fsum(r["weight"] for r in results)
    means = [fsum(r["weight"]*r["mean_W"][i] for r in results)/total for i in range(len(windows_s))]
    cov = [[fsum(r["weight"]*(r["mean_W"][i]-u)*(r["mean_W"][j]-v)
                 for r in results)/total for j,v in enumerate(means)] for i,u in enumerate(means)]
    if anchor_mix is not None:
        out.update(anchor_mix=anchor_mix,mix_bounds_W=[
            [min(r["mix_bounds_W"][i][0] for r in results),
             max(r["mix_bounds_W"][i][1] for r in results)] for i in range(len(windows_s))])
    if anchor_phase is not None:
        out.update(anchor_phase=anchor_phase,phase_bounds_W=[
            [min(r["phase_bounds_W"][i][0] for r in results),
             max(r["phase_bounds_W"][i][1] for r in results)] for i in range(len(windows_s))])
    return dict(out,status="computed",mean_W=means,covariance_W2=cov)


def interpolate(*, report, knots_Hz, max_step_Hz, tolerance, curvature_per_Hz2=None,
                sample_errors=None, analyzers=None, gauges=None, **request):
    """Use validated linear S segments for missing modal lines only."""
    from bisect import bisect_left
    from math import sqrt
    if gauges is not None:
        report = _registered(report,gauges,request["channels"],request["reference_planes_nm"])
    # Validate all existing channel registrations and the coherent line list.
    original = solve(report=report,**request)
    knots = [_frequency(s) for s in knots_Hz]
    step = _frequency(max_step_Hz)
    if (len(knots)<2 or knots!=sorted(set(knots)) or not _number(tolerance) or tolerance<0
            or curvature_per_Hz2 is not None and
            (not _number(curvature_per_Hz2) or curvature_per_Hz2<0)):
        raise ValueError("require increasing knots and nonnegative matrix tolerances")
    rows = {_frequency(r["frequency_Hz"]):r for r in report["samples"]+report["uncovered"]}
    if any(k not in rows for k in knots):
        raise ValueError("each knot must be a recorded frequency")
    n = len(request["channels"])

    errors = {}
    if sample_errors is not None:
        for item in sample_errors:
            f = _frequency(item["frequency_Hz"])
            value = item["frobenius"]
            if (f in errors or not _number(value) or value<0 or not isinstance(item["source"],str)
                    or not item["source"].strip()):
                raise ValueError("supply distinct attributed matrix error radii")
            errors[f] = value
        if errors.keys()!={f for f,r in rows.items() if r.get("status")=="solved"}:
            raise ValueError("supply errors for exactly the solved frequencies")

    def uncertainty(a,b,f):
        return float((b-f)/(b-a))*errors.get(a,0)+float((f-a)/(b-a))*errors.get(b,0)

    def matrix(row):
        if len(row["S"])!=n:
            raise ValueError("require square matrices")
        return [_vector(r,n) for r in row["S"]]

    def blend(a,b,f):
        t = float((f-a)/(b-a))
        return [[(1-t)*x+t*y for x,y in zip(u,v)]
                for u,v in zip(matrix(rows[a]),matrix(rows[b]))]

    evidence = []
    for a,b in zip(knots,knots[1:]):
        reasons,checks = [],[]
        if b-a>step:
            reasons.append("step")
        inside = sorted(f for f in rows if a<f<b)
        if not inside:
            reasons.append("untested")
        if any(rows[f].get("status")!="solved" or rows[f].get("passive") is not True
               for f in (a,*inside,b)):
            reasons.append("missing_or_nonpassive")
        else:
            for f in inside:
                delta = [x-y for u,v in zip(matrix(rows[f]),blend(a,b,f)) for x,y in zip(u,v)]
                error = sqrt(_power(delta))
                noise = uncertainty(a,b,f)+errors.get(f,0)
                checks.append(dict(frequency_Hz=str(f),matrix_error=error,data_allowance=noise))
                if error+noise>tolerance:
                    reasons.append("interpolation")
                if curvature_per_Hz2 is not None and error>noise+curvature_per_Hz2*float((f-a)*(b-f)/2):
                    reasons.append("curvature_conflict")
        evidence.append(dict(knots_Hz=[str(a),str(b)],checks=checks,reasons=sorted(set(reasons))))

    additions = []
    methods = []
    for line in original["lines"]:
        f = _frequency(line["frequency_Hz"])
        i = bisect_left(knots,f)
        if f in rows:
            method = dict(method="recorded")
            if f in errors:
                method["sample_error"] = errors[f]
                method["conditional_matrix_error"] = errors[f]
        elif not 0<i<len(knots):
            method = dict(method="outside")
        elif evidence[i-1]["reasons"]:
            method = dict(method="rejected",segment=i-1)
        else:
            a,b = knots[i-1:i+1]
            method = dict(method="interpolated",segment=i-1)
            method["sample_error"] = uncertainty(a,b,f)
            if curvature_per_Hz2 is not None:
                method["curvature_error"] = curvature_per_Hz2*float((f-a)*(b-f)/2)
                method["conditional_matrix_error"] = method["sample_error"]+method["curvature_error"]
            additions.append(dict(frequency_Hz=str(f),status="solved",passive=True,
                                  channels=request["channels"],power_unit=request["power_unit"],
                                  reference_planes_nm=request["reference_planes_nm"],
                                  S=[[[z.real,z.imag] for z in r] for r in blend(a,b,f)]))
        methods.append(method)

    result = solve(report=dict(report,samples=report["samples"]+additions),**request)
    if gauges is not None:
        result["gauges"] = gauges
    for line,method in zip(result["lines"],methods):
        line.update(method)
        if line["status"]=="computed" and (curvature_per_Hz2 is not None or
                                           "conditional_matrix_error" in method):
            radius = method.get("conditional_matrix_error",0)*sqrt(line["incident_power"])
            line["conditional_output_ranges"] = [[max(0.,sqrt(p)-radius)**2,(sqrt(p)+radius)**2]
                                                 for p in line["outgoing_power"]]
    if result["output_power"] is not None and all("conditional_output_ranges" in line
                                                 for line in result["lines"]):
        result["conditional_output_ranges"] = [
            [fsum(line["conditional_output_ranges"][j][k] for line in result["lines"])
             for k in range(2)] for j in range(n)]
    if sample_errors is not None:
        result["sample_errors"] = sample_errors
    if analyzers is not None:
        if not analyzers:
            raise ValueError("supply analyzer names and unit modal vectors")
        result["analyzers"] = {}
        for name,axis in analyzers.items():
            v = _vector(axis,n)
            if not isinstance(name,str) or not name.strip() or abs(_power(v)-1)>1e-12:
                raise ValueError("each analyzer requires a name and unit modal vector")
            records = []
            for line in result["lines"]:
                r = dict(frequency_Hz=line["frequency_Hz"],power=None)
                if line["status"]=="computed":
                    z = sum(x.conjugate()*y for x,y in zip(v,_vector(line["outgoing"],n)))
                    r.update(amplitude=[z.real,z.imag],power=_power([z]))
                    if "conditional_output_ranges" in line:
                        radius = line.get("conditional_matrix_error",0)*sqrt(line["incident_power"]*_power(v))
                        r["conditional_range"] = [max(0.,abs(z)-radius)**2,(abs(z)+radius)**2]
                records.append(r)
            item = dict(axis=axis,lines=records,power=None)
            if result["output_power"] is not None:
                item["power"] = fsum(r["power"] for r in records)
                if "conditional_output_ranges" in result:
                    item["conditional_range"] = [fsum(r["conditional_range"][k] for r in records)
                                                 for k in range(2)]
            result["analyzers"][name] = item
    return dict(result,segments=evidence,curvature_per_Hz2=curvature_per_Hz2,
                max_step_Hz=max_step_Hz,tolerance=tolerance)


def _quadratic(matrix, a):
    if len(matrix)!=len(a):
        raise ValueError("expected one loss matrix row per channel")
    return fsum((x.conjugate()*v*y).real for row,x in zip(matrix,a)
                for v,y in zip(_vector(row,len(a)),a))


def _areas(mesh,nx,ny):
    if len(mesh)!=ny+1 or any(len(row)!=nx+1 for row in mesh):
        raise ValueError("invalid vertex counts")
    for low,high in zip(mesh,mesh[1:]):
        for i in range(nx):
            a,b,c,d = low[i],low[i+1],high[i+1],high[i]
            area = ((c[0]-a[0])*(d[1]-b[1])-(c[1]-a[1])*(d[0]-b[0]))/2
            if not isfinite(area) or area<=0:
                raise ValueError("invalid column footprint")
            yield area


def _warp_grid(grid, layout, heat):
    """Keep true cell volumes and vertices for independent receivers."""
    nx,ny,nz = grid["shape"]
    dz = grid["spacing_m"][2]
    def metres(mesh):
        return [[[x*1e-9,y*1e-9] for x,y in row] for row in mesh]
    if "faces_nm" in layout:
        faces = list(map(metres,layout["faces_nm"]))
        if len(faces)!=nz+1:
            raise ValueError("invalid face count")
        volumes = []
        for lo,hi in zip(faces,faces[1:]):
            a,b = list(_areas(lo,nx,ny)),list(_areas(hi,nx,ny))
            mid = [[[(x+y)/2 for x,y in zip(u,v)] for u,v in zip(r,s)] for r,s in zip(lo,hi)]
            # Quadratic area along each ruled cell. Simpson is exact.
            volumes.extend((x+4*m+y)*dz/6 for x,m,y in zip(a,_areas(mid,nx,ny),b))
        grid.update(frame="swept_section",faces_m=faces)
    else:
        mesh = metres(layout["vertices_nm"])
        volumes = [a*dz for a in _areas(mesh,nx,ny)]*nz
        grid.update(frame="warped_section",vertices_m=mesh)
    grid.update(cell_volume_m3=volumes,generation_W_m3=[v/vol for v,vol in zip(heat,volumes)])


def heat(*, report, heat_fraction, **request):
    """Evaluate sampled Joule matrices without the optical solver or NumPy."""
    from math import prod
    if (not _number(heat_fraction) or not 0<=heat_fraction<=1 or report["power_unit"]!="W"
            or report["tables"][0].get("model")!="hybrid_band"):
        raise ValueError("require hybrid_band in watts and heat_fraction in [0,1]")
    receiver = solve(report=report,**request)
    samples = {_frequency(s["frequency_Hz"]):s for s in report["samples"]}
    layers = report["tables"][0]["parameters"].get("layers",[])
    sampled = [s for s,v in report["tables"][0].get("exterior_leads",{}).items() if "shape" in v]
    if (not layers and not sampled) or any("shape" not in layer for layer in layers):
        raise ValueError("sample all finite layers")
    sections = []
    for line,drive in zip(receiver["lines"],request["lines"]):
        if line["status"]!="computed":
            continue
        sample = samples[_frequency(line["frequency_Hz"])]
        a = _vector(line.get("native_incident",drive["incident"]),len(receiver["channels"]))
        line["radiation_W"] = {k:_quadratic(sample["radiation"][k],a) for k in sample["radiation"]}
        losses = [_quadratic(m,a) for m in sample["absorption"]]
        line["absorbed_W"] = losses
        line["balance_W"] = (line["incident_power"]-fsum(line["outgoing_power"])
                             -fsum(line.get("lead_absorbed_W",{}).values())
                             -fsum(line.get("other_guided_W",{}).values())-fsum(line["radiation_W"].values())-fsum(losses))
        if len(losses)!=len(layers) or len(sample["volumes"])!=len(layers):
            raise ValueError("incomplete section records")
        if set(sample.get("lead_volumes",{}))!=set(sampled):
            raise ValueError("incomplete lead records")
        volumes = sample["volumes"]+[sample["lead_volumes"][s] for s in sampled]
        flux = losses+[line["lead_absorbed_W"][s] for s in sampled]
        for i,v in enumerate(volumes):
            layout = {k:v[k] for k in ("origin_nm","spacing_nm","shape","regions","angle_rad")}
            for name in ("vertices_nm","faces_nm"):
                if name in v:
                    layout[name] = v[name]
            count = prod(layout["shape"])
            if len(v["absorption"])!=count or len(layout["regions"])!=count:
                raise ValueError("incomplete thermal volume")
            if len(sections)==i:
                sections.append(dict(layout=layout,absorbed_W=[0.]*count,outside_W=0.,flux_loss_W=0.))
            total = sections[i]
            if total["layout"]!=layout:
                raise ValueError("incompatible spectral grids")
            total["outside_W"] += _quadratic(v["outside"],a)
            total["flux_loss_W"] += flux[i]
            for j,m in enumerate(v["absorption"]):
                total["absorbed_W"][j] += _quadratic(m,a)
    for section in sections:
        layout = section.pop("layout")
        pitch = [v*1e-9 for v in layout["spacing_nm"]]
        heat_W = [v*heat_fraction for v in section["absorbed_W"]]
        angle = layout["angle_rad"]
        grid = dict(origin_m=[v*1e-9 for v in layout["origin_nm"]],spacing_m=pitch,
                    shape=layout["shape"],frame="bench",generation_W_m3=[v/prod(pitch) for v in heat_W])
        if angle:
            grid.update(frame="rotated_section",angle_rad=angle)
        if "vertices_nm" in layout or "faces_nm" in layout:
            _warp_grid(grid,layout,heat_W)
        section.update(grid=grid,heat_W=heat_W,regions=layout["regions"],
                       quadrature_delta_W=fsum(section["absorbed_W"])+section["outside_W"]-section["flux_loss_W"])
    extra = {}
    if sampled:
        leads = dict(zip(sampled,sections[len(layers):]))
        sections = sections[:len(layers)]
        extra["covered_leads"] = leads
        extra["lead_grids"] = ({s:q["grid"] for s,q in leads.items()} if receiver["status"]=="computed" else None)
    return dict(status=receiver["status"],receiver=receiver,heat_fraction=heat_fraction,**extra,
                covered_sections=sections,grids=[s["grid"] for s in sections] if receiver["status"]=="computed" else None)


def feedback(*, report, load, load_source, load_gauges=None, max_condition, **request):
    """Close a passive return network on exported modes. Other fields stay open."""
    import numpy as np
    if (not _number(max_condition) or max_condition<1 or
            not isinstance(load_source,str) or not load_source.strip()):
        raise ValueError("supply a load source and finite condition limit >= 1")
    free = solve(report=report,**request)
    channels,planes = request["channels"],request["reference_planes_nm"]
    n = len(channels)
    # Validate the return's registration and response metadata even at gaps.
    solve(report=load,**dict(request,source=load_source,gauges=load_gauges))

    def indexed(model,gauges):
        if gauges is not None:
            model = _registered(model,gauges,channels,planes)
        return {_frequency(row["frequency_Hz"]):row for row in model["samples"]+model["uncovered"]}

    def matrix(row):
        m = np.array([_vector(v,n) for v in row["S"]])
        if row["passive"] is not True or np.linalg.norm(m,2)>1+1e-7:
            raise ValueError("require passive device and return matrices")
        return m

    def pairs(v):
        return [[float(z.real),float(z.imag)] for z in v]

    devices = indexed(report,request.get("gauges"))
    loads = indexed(load,load_gauges)
    lines,checks = [],[]
    for src,base in zip(request["lines"],free["lines"]):
        f = _frequency(src["frequency_Hz"])
        check = dict(frequency_Hz=str(f),status=base["status"],source_power=base["incident_power"])
        checks.append(check)
        if base["status"]!="computed":
            continue
        target = loads.get(f)
        if target is None or target["status"]!="solved":
            check.update(status="missing_load",reason="not_sampled" if target is None else target["status"])
            continue
        s,r = matrix(devices[f]),matrix(target)
        rhs = np.array(_vector(src["incident"],n))
        system = np.eye(n)-r@s
        singular = np.linalg.svd(system,compute_uv=False)
        # Include absolute amplification so even a scalar pole is screened.
        scale = max(1.,float(singular[0]))
        check.update(min_singular=float(singular[-1]),scale=scale)
        if singular[-1]<=0 or singular[-1]<scale/max_condition:
            check.update(status="unresolved_return")
            continue
        a = np.linalg.solve(system,rhs)
        b = s@a
        returned = r@b
        lines.append(dict(frequency_Hz=str(f),incident=pairs(a)))
        check.update(incident=pairs(a),returned=pairs(returned),outgoing=pairs(b),
                     residual_norm=float(np.linalg.norm(a-rhs-returned)),
                     return_power=_power(returned),net_load_power=_power(b)-_power(returned),
                     source_cross_power=float(2*np.vdot(rhs,returned).real),
                     net_device_power=_power(a)-_power(b))
    covered = solve(report=report,**dict(request,lines=lines)) if lines else None
    complete = len(lines)==len(checks)
    if covered:
        matched = {_frequency(row["frequency_Hz"]):row for row in covered["lines"]}
        for check,base in zip(checks,free["lines"]):
            if check["status"]=="computed" and "windows_W" in base:
                reading = matched[_frequency(check["frequency_Hz"])]["windows_W"]
                check["window_delta_W"] = {k:reading[k]["total"]-v["total"]
                                           for k,v in base["windows_W"].items()}
    return dict(status="computed" if complete else "partial" if lines else "unresolved",
                load_source=load_source,free=free,checks=checks,max_condition=max_condition,
                covered_receiver=covered,loaded_lines=lines if complete else None,
                uncovered_source_power=fsum(q["source_power"] for q in checks if q["status"]!="computed"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, nargs="?", help="circuit report in place of inline report")
    parser.add_argument("--heat-fraction",type=float,help="evaluate saved hybrid section heat")
    parser.add_argument("--interpolate",action="store_true",help="check held frequencies for S interpolation")
    parser.add_argument("--gates",action="store_true")
    parser.add_argument("--feedback",action="store_true",help="close a passive modal return with NumPy")
    args = parser.parse_args()
    if args.feedback and (args.gates or args.interpolate or args.heat_fraction is not None):
        parser.error("close returns before applying other readers")
    if args.gates and (args.interpolate or args.heat_fraction is not None):
        parser.error("gate exact ensembles separately")
    if args.interpolate and args.heat_fraction is not None:
        parser.error("heat requires exact frequencies")
    try:
        request = json.load(sys.stdin)
        if args.report:
            if "report" in request:
                raise ValueError("supply report only once")
            request["report"] = json.loads(args.report.read_text(encoding="utf8"))
        output = ((feedback if args.feedback else gates if args.gates else interpolate if args.interpolate else solve)(**request) if args.heat_fraction is None
                  else heat(**request,heat_fraction=args.heat_fraction))
        print(json.dumps(output, allow_nan=False))
    except (OSError, ValueError, ZeroDivisionError, OverflowError, KeyError, TypeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
