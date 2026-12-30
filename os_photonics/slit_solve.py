"""Propose and independently check both sides of a uniform-sphere comparison."""
import json
import sys
from . import solve
from .slit_family import _coefficients, _field, _links, bound
from .complex_gain import _pair, _real


def _json(z):
    return [float(z.real),float(z.imag)]


def _validate(study):
    keys = {"source","wavelength_nm","radius_nm","radius_error_nm","n","index_radius",
            "max_order","slit_half_deg","offset_limit_deg","gain_error","readings","margin","error"}
    extra = {"phase_error_rad","observation_error","differential_gain","differential_offset_deg"}
    if not keys <= set(study) <= keys|extra|{"gain_links","offset_links","slit_slope","slope_error","shared_slope","slit_phase_rad"} or not 1<=len(study["readings"])<=64:
        raise ValueError("supply a single family and 1–64 unweighted readings")
    for k in ("radius_error_nm","index_radius","slit_half_deg","offset_limit_deg",
              "gain_error","error","margin",*extra):
        if _real(study.get(k,0))<0:
            raise ValueError("expected nonnegative limits")
    if (_real(study.get("slope_error",0))<0 or type(study.get("shared_slope",True)) is not bool or
            abs(_real(study.get("slit_slope",0)))+_real(study.get("slope_error",0))>1):
        raise ValueError("unexpected slit calibration")
    _pair(study["n"])
    for row in study["readings"]:
        if (set(row)!={"angle_deg","channel","counter","observed","group"} or
                not isinstance(row["group"],str) or not row["group"].strip()):
            raise ValueError("expected unweighted readings in named groups")


def _validate_candidate(study,candidate):
    _validate(study)
    if set(candidate)!={"radius_nm","n","groups"}:
        raise ValueError("unexpected candidate format")
    groups = candidate["groups"]
    radius = candidate["radius_nm"]
    n = candidate["n"]
    if abs(_real(radius)-_real(study["radius_nm"]))>_real(study["radius_error_nm"]):
        raise ValueError("radius outside prior")
    def disk(value,center,limit):
        a,b = _pair(value)
        x,y = _pair(center)
        if _real(limit)<0 or (a-x)**2+(b-y)**2>_real(limit)**2:
            raise ValueError("complex value outside prior")
    disk(n,study["n"],study["index_radius"])
    if set(groups)!={r["group"] for r in study["readings"]} or not groups:
        raise ValueError("supply exactly the observed groups")
    linked = {}
    for name,g in groups.items():
        if set(g)!={"gain","offset_deg"}:
            raise ValueError("unexpected calibration format")
        for field,kind in (("gain","gain_links"),("offset_deg","offset_links")):
            key = (kind,_links(groups,study.get(kind))[name])
            value = _pair(g[field]) if field=="gain" else _real(g[field])
            if linked.setdefault(key,value)!=value:
                raise ValueError("candidate violates a shared calibration")
        disk(g["gain"],[1,0],study["gain_error"])
        if abs(_real(g["offset_deg"]))>_real(study["offset_limit_deg"]):
            raise ValueError("offset outside prior")
    jobs = {}
    for row in study["readings"]:
        shift = groups[row["group"]]["offset_deg"]
        t = float(_real(row["angle_deg"])+_real(shift))
        _pair(row["counter"])
        z = tuple(row["counter"])
        _pair(row["observed"])
        if row["channel"] not in ("S1","S2"):
            raise ValueError("unknown channel")
        jobs.setdefault(z,[]).append(t)
    return jobs


def check(*, study, candidate):
    """Check a concrete witness with direct radial propagation. Use zero extra errors."""
    jobs = _validate_candidate(study,candidate)
    radius,n,groups = (candidate[k] for k in ("radius_nm","n","groups"))
    tasks = [dict(task="radialsphere",wavelength_nm=study["wavelength_nm"],source=study["source"],
                  layers=[dict(outer_nm=radius,n=n)],max_order=study["max_order"],steps=256,
                  counter=dict(amplitude=list(z)),angles_deg=angles,
                  slit_half_deg=study["slit_half_deg"],slit_slope=study.get("slit_slope",0),
                  slit_phase_rad=study.get("slit_phase_rad",0),
                  force_irradiance_W_m2=1)
             for z,angles in jobs.items()]
    fields = {z:iter(item["result"]["standing"]["slit"]["angular"])
              for z,item in zip(jobs,solve(tasks))}
    values,errors = [],[]
    for row in study["readings"]:
        data = next(fields[tuple(row["counter"])])
        value = complex(*groups[row["group"]]["gain"])*complex(*data[row["channel"]])
        values.append(_json(value))
        errors.append(abs(value-complex(*row["observed"])))
    upper = max(errors)+study["margin"]
    return dict(status="not_excluded" if upper<=study["error"] else "unresolved",
                upper=upper,predicted=values,errors=errors)


def compare(*, study, phases=32, correlated=False):
    """SciPy proposes both a candidate and a separating direction. Neither is trusted."""
    return _compare(study=study,phases=phases,correlated=correlated)


def _compare(*, study, phases, correlated, linear_window=None):
    if type(phases)!=int or not 8<=phases<=128:
        raise ValueError("expected 8 to 128 phases")
    _validate(study)
    rows = study["readings"]
    # Validate the study and distinguish unavailable coefficient bounds.
    probe = bound(**dict(study,readings=[dict(r,weight=[1,0]) for r in rows]))
    if "lower" not in probe:
        return probe
    report = _coefficients(**{k:study[k] for k in ("wavelength_nm","radius_nm","n",
                                                  "max_order","radius_error_nm","index_radius")})
    def linearize(row):
        return _field(report,complex(*row["counter"]),row["angle_deg"],
                             int(row["channel"]=="S2"),study["slit_half_deg"],
                             study["offset_limit_deg"],study["gain_error"],study.get("slit_slope",0),
                             phase_rad=study.get("slit_phase_rad",0))
    proposal = _proposal(study,phases,linear_window,linearize)
    if "candidate" not in proposal:
        return proposal
    candidate,weighted = proposal["candidate"],proposal["weighted"]
    lower = bound(**dict(study,readings=weighted),correlated=correlated)
    result = check(study=study,candidate=candidate)
    if lower["lower"]>result["upper"]:
        raise ArithmeticError("inconsistent bounds")
    status = "excluded" if lower["status"]=="excluded" else result["status"]
    return dict(status=status,candidate=candidate,check=result,projection=lower,
                weights=[r["weight"] for r in weighted])


def _proposal(study,phases,linear_window,linearize):
    """The LP only proposes. Each caller replays its own angular response."""
    import numpy as np
    from scipy.optimize import linprog
    rows = study["readings"]
    groups = list(dict.fromkeys(r["group"] for r in rows))
    gain = _links(groups,study.get("gain_links"))
    angle = _links(groups,study.get("offset_links"))
    disks = list(dict.fromkeys(gain.values()))
    shifts = list(dict.fromkeys(angle.values()))
    dim = 3+2*len(disks)+len(shifts)
    def indices(name):
        return 3+2*disks.index(gain[name]),3+2*len(disks)+shifts.index(angle[name])
    A = np.zeros((len(rows),dim),complex)
    y = np.zeros(len(rows),complex)
    for i,row in enumerate(rows):
        c,r,d,a,g,_ = linearize(row)
        y[i] = complex(*row["observed"])-c
        A[i,:3] = r,d,1j*d
        j,k = indices(row["group"])
        A[i,j:j+2] = g,1j*g
        A[i,k] = a
    u = np.exp(2j*np.pi*np.arange(phases)/phases)
    # Inscribed polygons keep the proposed index and gains inside their disks.
    angles = np.column_stack((u.real,u.imag))
    size = len(rows)*phases
    M = np.zeros((size+(len(disks)+1)*phases,dim+1))
    rhs = np.full(len(M),np.cos(np.pi/phases))
    M[:size,:dim] = -(A[:,None,:]*u[None,:,None]).real.reshape(size,dim)*1e4
    M[:size,-1] = -1
    rhs[:size] = -(y[:,None]*u).real.ravel()*1e4
    for k in range(1+len(disks)):
        start = size+k*phases
        M[start:start+phases,2*k+1:2*k+3] = angles
    if linear_window is not None:
        # Proposal only. No feasibility or exclusion claim relies on this row.
        gradient,lo,hi = linear_window
        constraints = np.zeros((2,dim+1))
        constraints[0,:3] = gradient
        constraints[1,:3] = -np.asarray(gradient)
        M = np.vstack((M,constraints))
        rhs = np.r_[rhs,hi,-lo]
    sol = linprog(np.r_[np.zeros(dim),1.],A_ub=M,b_ub=rhs,
                  bounds=[(-1,1)]*dim+[(0,None)],method="highs-ds")
    if not sol.success:
        return dict(status="unresolved",reason=sol.message)
    weights = -sol.ineqlin.marginals[:size].reshape(-1,phases)@u
    weighted = [dict(row,weight=_json(w)) for row,w in zip(rows,weights)]
    if abs(weights).sum()==0:
        weighted[0]["weight"] = [1,0]
    # Leave a small relative cushion for conversion of a boundary point to JSON.
    x = np.clip(sol.x[:-1],-1,1)*(1-1e-9)
    def change(k):
        z = complex(x[k],x[k+1])
        return z/max(1.,abs(z))
    candidate = dict(radius_nm=float(study["radius_nm"]+x[0]*study["radius_error_nm"]),
                     n=_json(complex(*study["n"])+change(1)*study["index_radius"]),groups={})
    for name in groups:
        j,k = indices(name)
        candidate["groups"][name] = dict(offset_deg=float(x[k]*study["offset_limit_deg"]),
                                         gain=_json(1+change(j)*study["gain_error"]))
    return dict(candidate=candidate,weighted=weighted)


if __name__=="__main__":
    q = json.load(sys.stdin)
    json.dump((check if "candidate" in q else compare)(**q),sys.stdout,allow_nan=False)
