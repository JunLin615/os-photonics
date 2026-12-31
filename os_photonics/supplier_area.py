"""Continuous incoherent illumination of passive polarized power surfaces."""
from itertools import product
from math import fsum, sqrt

from .supplier_phase import _number, _key, register


def _box(row):
    a,b = map(_number,row["wavelength_nm"])
    c,d = map(_number,row["angle_deg"])
    if not (0<a<b and -90<c<d<90):
        raise ValueError("expected increasing wavelength and signed angle")
    return a,b,c,d


def _weights(box,x,y):
    a,b,c,d = box
    u,v = (x-a)/(b-a),(y-c)/(d-c)
    return (1-u)*(1-v),(1-u)*v,u*(1-v),u*v


def _cells(box, patches):
    a,b,c,d = box
    xs,ys = {a,b},{c,d}
    for (l,h,s,t),*_ in patches:
        if l<b and h>a and s<d and t>c:
            xs.update((max(l,a),min(h,b)))
            ys.update((max(s,c),min(t,d)))
    xs,ys = sorted(xs),sorted(ys)
    for (l,h),(s,t) in product(zip(xs,xs[1:]),zip(ys,ys[1:])):
        active = {}
        for rect,key,indices,error in patches:
            i,j,k,m = rect
            if i<=l and j>=h and k<=s and m>=t:
                if key in active:
                    raise ValueError("overlapping power surfaces")
                active[key] = rect,indices,error
        yield (l,h,s,t),active


def _moments(box,density,cell):
    # Positive tensor Gauss weights integrate density times each bilinear
    # basis exactly in real arithmetic, including on clipped rectangles.
    l,h,s,t = cell
    nodes = [(1+i/sqrt(3))/2 for i in (-1,1)]
    for u,v in product(nodes,repeat=2):
        x,y = l+u*(h-l),s+v*(t-s)
        if not l<x<h or not s<y<t:
            raise ValueError("insufficient resolution for quadrature nodes")
        power = fsum(w*z for w,z in zip(_weights(box,x,y),density))
        yield x,y,power*(h-l)*(t-s)/4


def solve(*, table, patches, beams, gates, contrasts=None, gains=None, observations=()):
    """Optimize gates over common corner powers and cell-averaged outputs."""
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    if not beams or not gates or table["spectrum"].get("resolved_outputs") is not True:
        raise ValueError("need beams, named gates and resolved power channels")
    channels = register(spectrum=table["spectrum"],phase=table["phase"])["channels"]
    bounds = [r["fraction"] for r in channels]
    index = {_key(r):i for i,r in enumerate(channels)}
    surfaces = {"s":[],"p":[]}
    for p in patches:
        box = a,b,c,d = _box(p)
        tail = _key(dict(p,wavelength_nm=a,angle_deg=c))[2:]
        error = _number(p["error_fraction"])
        if error<0 or not p["source"].strip():
            raise ValueError("need nonnegative surface bound and source")
        corners = [index[(x,y)+tail] for x,y in product((a,b),(c,d))]
        surfaces[tail[0]].append((box,tail[2]+"_"+tail[1],corners,error))

    matrix,limits = [],[]
    def limit(row,value):
        scale = max(abs(value),max(map(abs,row.values()),default=0)) or 1
        matrix.append({i:v/scale for i,v in row.items() if v})
        limits.append(value/scale)

    columns = {}
    for key,i in index.items():
        columns.setdefault(key[:3],{})[i] = 1.
    for row in columns.values():
        limit(row,1.)

    calibration = {}
    for name,pair in (gains or {}).items():
        low,high = map(_number,pair)
        if not name or not 0<low<=high:
            raise ValueError("expected positive calibration interval")
        calibration[name] = len(bounds)
        bounds.append((low,high))

    def observe(row,record,field):
        low,high = map(_number,record[field])
        if not 0<=low<=high:
            raise ValueError("invalid reading")
        upper,lower = row.copy(),{i:-v for i,v in row.items()}
        if "gain" in record:
            i = calibration[record["gain"]]
            upper[i],lower[i] = -high,low
            low = high = 0.
        limit(upper,high)
        limit(lower,-low)

    for obs in observations:
        row = {}
        for term in obs["terms"]:
            i = index[_key(term)]
            weight = _number(term["weight"])
            if weight<=0:
                raise ValueError("positive calibration weights required")
            row[i] = row.get(i,0.)+weight
        if not row:
            raise ValueError("empty observation")
        observe(row,obs,"reading")

    keys = ("R_s","R_p","T_s","T_p")
    reports, currents = [],[]
    for beam in beams:
        box = _box(beam)
        density = list(map(_number,beam["density_W_nm_deg"]))
        response = {k:_number(v) for k,v in beam["response_A_W"].items()}
        if (len(density)!=4 or min(density)<0 or _number(beam["duration_s"])<0
                or not response or response.keys()-set(keys) or min(response.values())<0):
            raise ValueError("invalid density, response or exposure")
        current,cells = {},[]
        for cell,active in _cells(box,surfaces[beam["polarization"]]):
            nodes = list(_moments(box,density,cell))
            power = fsum(z for x,y,z in nodes)
            if not power:
                continue
            l,h,s,t = cell
            total,errors,midpoint = {},{},{}
            for key in keys:
                j = len(bounds)
                bounds.append((0.,1.))
                total[j] = 1.
                current[j] = power*response.get(key,0.)
                if key not in active:
                    continue
                rect,indices,error = active[key]
                coeff = [fsum(z*_weights(rect,x,y)[i] for x,y,z in nodes)/power
                         for i in range(4)]
                row = {k:-v for k,v in zip(indices,coeff)}
                row[j] = 1.
                limit(row,error)
                limit({k:-v for k,v in row.items()},error)
                errors[key] = power*error
                # Worst absolute midpoint discrepancy over independent priors.
                diff = [power*(x-y) for x,y in zip(coeff,_weights(rect,(l+h)/2,(s+t)/2))]
                midpoint[key] = max(abs(fsum(v*bounds[i][side if v>=0 else 1-side]
                                              for i,v in zip(indices,diff))) for side in (0,1))
            limit(total,1.)
            cells.append(dict(region=cell,incident_W=power,missing=sorted(set(keys)-active.keys()),
                              surface_error_W=errors,midpoint_difference_W=midpoint))
        currents.append(current)
        reports.append(dict(cells=cells,incident_W=fsum(c["incident_W"] for c in cells),
            uncovered_W={k:fsum(c["incident_W"] for c in cells if k in c["missing"]) for k in keys},
            uncovered_receiver_W=fsum(c["incident_W"] for c in cells
                                      if any(response.get(k) for k in c["missing"])),
            surface_error_A=fsum(response.get(k,0)*v for c in cells for k,v in c["surface_error_W"].items()),
            midpoint_difference_A=fsum(response.get(k,0)*v for c in cells
                                       for k,v in c["midpoint_difference_W"].items())))

    charges = {}
    for name,gate in gates.items():
        dt = list(map(_number,gate["gate_s"]))
        if (not name or len(dt)!=len(beams) or
                any(not 0<=v<=b["duration_s"] for v,b in zip(dt,beams))):
            raise ValueError("one valid gate duration per illumination required")
        row = charges[name] = {k:v*d for d,r in zip(dt,currents) for k,v in r.items()}
        if "reading_C" in gate:
            observe(row,gate,"reading_C")
        elif "gain" in gate:
            raise ValueError("gain requires a reading")
    differences = {}
    for name,weights in (contrasts or {}).items():
        if not weights or weights.keys()-charges.keys():
            raise ValueError("unknown gate")
        differences[name] = {i:fsum(_number(w)*charges[g][i] for g,w in weights.items())
                             for i in charges[next(iter(charges))]}
    entries = [(i,j,v) for i,row in enumerate(matrix) for j,v in row.items()]
    ii,jj,vv = zip(*entries)
    A = coo_matrix((vv,(ii,jj)),shape=(len(matrix),len(bounds))).tocsr()

    def interval(row):
        scale = max(map(abs,row.values()),default=0) or 1
        objective = np.zeros(len(bounds))
        for i,x in row.items():
            objective[i] = x/scale
        values = []
        for sign in (1,-1):
            fit = linprog(sign*objective,A_ub=A,b_ub=limits,bounds=bounds,method="highs")
            if not fit.success:
                raise ArithmeticError(fit.status,fit.message)
            values.append(float(sign*fit.fun*scale))
        return values

    try:
        for report,row in zip(reports,currents):
            report["current_A"] = interval(row)
        return dict(status="conditional",beams=reports,
                    gains={k:interval({i:1.}) for k,i in calibration.items()},
                    charge_C={k:interval(r) for k,r in charges.items()},
                    contrast_C={k:interval(r) for k,r in differences.items()})
    except ArithmeticError as exc:
        return dict(status="incompatible" if exc.args[0]==2 else "unresolved",
                    diagnostic=str(exc))


def example():
    meta = dict(specimen="window",side="front",planes="faces",basis="flux sp",
                source="synthetic",instrument="ideal",kind="synthetic")
    rows = [dict(wavelength_nm=w,angle_deg=a,polarization="s",T_s=[.2+.1*(w-500)]*2)
            for w,a in product((500,501,502),(0,1,2))]
    table = register(spectrum=dict(meta,passive_bounds=True,resolved_outputs=True,rows=rows),
                     phase=dict(meta,time="-iwt",rows=[]))
    patches = [dict(wavelength_nm=[w,w+1],angle_deg=[t,t+1],polarization="s",
                    output="s",quantity="T",error_fraction=.01,source="synthetic")
               for w,t in [(500,0),(500,1),(501,0)]]
    beam = dict(wavelength_nm=[500,502],angle_deg=[0,2],density_W_nm_deg=[1e-6,1e-6,3e-6,3e-6],
                response_A_W=dict(T_s=.5),duration_s=.002,polarization="s")
    return dict(table=table,patches=patches,beams=[beam],
                gates=dict(early=dict(gate_s=[.001]),full=dict(gate_s=[.002])),
                contrasts=dict(null={"early":2,"full":-1}))
