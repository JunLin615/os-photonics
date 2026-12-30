"""Transfer coherent pilot moments for an arbitrary complex slit response."""
import json
import sys
from math import cos, sin, radians, isfinite, sqrt, fsum

from .complex_gain import _real, _pair
from .slit_reference import _disk
from .slit_axes import calibrate, shared_radius
from .slit_masks import cells
from .slit_energy import monitor, orthogonal
from .slit_counts import project
from .slit_family import _basis, _coefficients, _field
from .slit_direction import interval


def _ratio(value, error, zero, noise, drift=0.):
    # True denominator is (zero+e)*(1+d), |e|<=noise, |d|<=drift.
    point = value/zero
    radius = (error+abs(point)*(noise+drift*(abs(zero)+noise)))/(
        (abs(zero)-noise)*(1-drift))
    if not isfinite(abs(point)+radius):
        raise ArithmeticError("nonfinite moment ratio")
    return dict(center=[point.real,point.imag],radius=radius)


def _correction(study, row, report, first, second, variation, beam):
    """Difference from a uniform slit, per channel, including gain and beam drift."""
    half = study["slit_half_deg"]
    shift = study["offset_limit_deg"]+study.get("differential_offset_deg",0)
    z = complex(*_pair(row["counter"]))
    component = int(row["channel"]=="S2")
    m1 = complex(*first["center"])
    m2 = complex(*second["center"])-1/3
    d1,d2 = first["radius"],second["radius"]
    center = 0j
    cost = report["amplitude_tail"]*(1+abs(z)*(1+beam))*(variation+1)
    for term,basis in zip(report["terms"],_basis(len(report["terms"]))):
        for k,key in enumerate(("a","b")):
            f = term[key]
            c,r,d = (complex(*f[name]) for name in ("center","radius","index"))
            phase = 1+(-1)**(term["l"]+1+k)*z
            width = abs(r)+abs(d)+f["error"]
            defect = abs(phase)*width+abs(z)*beam*(abs(c)+width)
            value = 0j
            error = 0.
            for m,y in enumerate(basis[k^component]):
                t = radians(m*row["angle_deg"])
                h = radians(m*half)
                motion = radians(m*shift)
                # Expansion in aperture coordinate around the shifted center.
                # Both measures have mass 1. Bound sine and cosine motion by
                # |delta|, and the third derivative by 1 everywhere.
                value -= y*(sin(t)*h*m1+cos(t)*h*h*m2/2)
                error += abs(y)*(h*(d1+motion*abs(m1))
                                 +h*h/2*(d2+motion*abs(m2))
                                 +h**3/6*(variation+.25))
            center += phase*c*value
            cost += abs(phase*c)*error+defect*(abs(value)+error)
    gain = (1+study["gain_error"])*(1+study.get("differential_gain",0))-1
    return center,cost+gain*(abs(center)+cost)


def _readout(rows,channels,settings,zero,noise,drift,center,read,individual):
    """One complex projection per drift block and only one shared pilot ratio."""
    groups = {}
    for i,row in enumerate(rows):
        groups.setdefault(None if center is None else row["group"],[]).append(i)
    pilot,dp = (1.,0.) if center is None else read(center["pilot"])
    if abs(pilot)<=dp:
        return None
    weights = [abs(complex(*_pair(row["weight"]))) for row in rows]
    norm = fsum(weights)
    if not norm or not isfinite(norm):
        raise ValueError("expected a finite nonzero projection")
    value = 0j
    error = 0.
    for name,indices in groups.items():
        subset = [channels[i] for i in indices]
        total = fsum(weights[i] for i in indices)
        if not total and not individual:
            raise ValueError("each center requires a nonzero projection")
        if individual:
            # An unknown real-linear map does not commute with complex
            # weights. Invert each channel before summing projections.
            disks = [read({k:v for k,v in r.items() if k!="weight"}) for r in subset]
            values = [v for v,e in disks]
            point = sum(v*complex(*rows[i]["weight"]) for i,v in zip(indices,values))/(total or 1)
            radius = fsum(weights[i]*e for i,(_,e) in zip(indices,disks))/(total or 1)
        else:
            real = project(channels=subset,**settings)
            imag = project(channels=[dict(r,weight=[r["weight"][1],-r["weight"][0]])
                                     for r in subset],**settings)
            values = [complex(*v) for v in real["amplitudes"]]
            point = complex(real["estimate"],imag["estimate"])
            radius = sqrt(2)*real["radius"]
        monitor,dm = (1.,0.) if center is None else read(center["blocks"][name])
        if abs(monitor)<=dm:
            return None
        # Remove the block center first. A single unknown pilot center
        # multiplies the signed sum, including cancellations between blocks.
        part = _ratio(point,radius,monitor,dm,drift if center is not None else 0.)
        fraction = total/norm
        value += fraction*complex(*part["center"])
        error += fraction*part["radius"]
        for i,y in zip(indices,values):
            rows[i]["estimate"] = y*pilot/monitor/zero
    return _ratio(value*pilot,abs(value)*dp+(abs(pilot)+dp)*error,zero,noise,
                  drift if center is None else 0.)


def solve(*, pilot, receiver, alpha, matched, drift, modulus_cap=None, center=None, axes=None,
          shared_axes=False, masks=None, power=None, residual_phases=None):
    """Pilot frames use fixed real amplitude masks 1, x and x² on [-1,1]."""
    if (not 8e-12<=_real(alpha)<1 or not 0<=_real(drift)<1
            or (power is None and _real(modulus_cap)<=0) or len(pilot)!=3):
        raise ValueError("expected three masks, positive modulus cap, drift below one and risk")
    if matched is not True:
        return dict(status="unresolved",reason="require shared coherent calibration")
    study = receiver["study"]
    if {"slit_slope","slit_phase_rad","slope_error","phase_error_rad","shared_slope"} & set(study):
        raise ValueError("pilot moments supply the entire angular weighting")
    if _real(study["slit_half_deg"])<=0 or _real(study["margin"])<0:
        raise ValueError("expected positive half-width and nonnegative margin")
    if power is not None and (modulus_cap is not None or masks is None or masks.get("layout","mean")!="mean"):
        raise ValueError("power replaces the modulus cap for mean masks")
    allocation = 8 if power is None else 10
    if center is not None:
        groups = {row["group"] for row in study["readings"]}
        if (set(center)!={"pilot","blocks","stable"} or center["stable"] is not True
                or set(center["blocks"])!=groups):
            return dict(status="unresolved",reason="require stable centers for all groups")
        allocation += 4*len(groups)
    if type(shared_axes) is not bool or (shared_axes and axes is None):
        raise ValueError("shared axes require calibration frames")
    if residual_phases is not None and (axes is None or type(residual_phases) is not int
                                       or not 8<=residual_phases<=128):
        raise ValueError("adaptive projection needs calibrated channel disks and 8–128 phases")
    diagnostics = {}
    if axes is not None:
        if receiver["stationary"] is not True or receiver["independent_poisson"] is not True:
            raise ValueError("require stationary independent Poisson frames")
        # Replace a weighted projection per block by individual channel disks.
        if "end" in axes:
            allocation += 8 if "middle" in axes else 4
        allocation += 4+2*(len(study["readings"])-(len(groups) if center is not None else 1))
        risk = alpha/allocation
        read,diagnostics = calibrate(axes,risk,study["source"])
        if read is None:
            return dict(status="unresolved",axes=diagnostics)
    else:
        risk = alpha/allocation
        def read(frame):
            return _disk(frame,risk,study["source"])
    disks = [read(frame) for frame in pilot]
    zero,noise = disks[0]
    base = dict(source=study["source"],alpha=alpha,throughput=[zero.real,zero.imag],noise=noise)
    if axes is not None:
        base["axes"] = diagnostics
    if abs(zero)<=noise:
        return dict(base,status="unresolved",reason="pilot throughput may vanish")
    if power is not None:
        energy = monitor(risk=risk,**power)
        base["power"] = energy
        if energy["status"]!="bounded":
            return dict(base,status=energy["status"])
        modulus_cap = sqrt(energy["energy"][1])
    variation = modulus_cap/(abs(zero)-noise)
    if variation<1:
        return dict(base,status="incompatible",reason="pilot exceeds modulus cap")
    if masks is not None:
        report = cells(**masks,modulus_cap=modulus_cap)
        if power is not None:
            audit = orthogonal(masks["edges"],report["amplitudes"],disks,
                               report["fabrication"],energy["energy"][1])
            base["orthogonal"] = audit
            if audit["status"]!="bounded":
                return dict(base,status=audit["status"])
            report["discretization"] = [min(a,b) for a,b in
                                        zip(report["discretization"],audit["defect"])]
            report["total"] = [a+b for a,b in zip(report["discretization"],report["fabrication"])]
        base["masks"] = {k:v for k,v in report.items() if k!="amplitudes"}
        disks[1:] = [(v,e+d) for (v,e),d in zip(disks[1:],report["total"])]
    first,second = [_ratio(v,e,zero,noise) for v,e in disks[1:]]
    if any(abs(complex(*m["center"]))>variation+m["radius"] for m in (first,second)):
        return dict(base,status="incompatible",reason="moment exceeds modulus cap")
    rows = []
    channels = []
    for reading in study["readings"]:
        row = dict(reading)
        frame = row.pop("frame")
        if "weight" in frame or "observed" in row or "estimate" in row:
            raise ValueError("expected fixed weights and raw counts")
        channels.append(dict(frame,weight=row["weight"]))
        rows.append(row)
    options = dict(receiver)
    del options["study"]
    settings = dict(source=study["source"],alpha=risk,stationary=options.pop("stationary"),
                    independent_poisson=options.pop("independent_poisson"))
    projection = _readout(rows,channels,settings,zero,noise,drift,center,read,axes is not None)
    if projection is None:
        return dict(base,status="unresolved",reason="center reference may vanish")
    if shared_axes:
        radius = shared_radius(read,diagnostics,pilot,center,rows,channels,drift,
                               complex(*projection["center"]))
        diagnostics.update(channelwise_radius=projection["radius"],shared_radius=radius)
        if radius is not None:
            projection["radius"] = min(radius,projection["radius"])
    base.update(first=first,second=second,projection=projection,variation=variation)
    report = _coefficients(**{k:study[k] for k in ("wavelength_nm","radius_nm","n",
                                                   "max_order","radius_error_nm","index_radius")})
    if report["status"]!="bounded":
        return dict(base,status="unresolved",reason="coefficient_range")
    beam = (abs(options.get("common_complex_error",0))
            +abs(options.get("common_amplitude_error",0))
            +abs(radians(options.get("common_phase_deg",0))))
    norm = fsum(abs(complex(*r["weight"])) for r in rows)
    costs = []
    groups = options.get("beam_groups")
    for i,row in enumerate(rows):
        if groups is not None:
            beam = groups["radii"][groups["labels"][i]]
        shift,cost = _correction(study,row,report,first,second,variation,beam)
        adjusted = row.pop("estimate")-shift
        row["observed"] = [adjusted.real,adjusted.imag]
        costs.append(cost)
    remainder = fsum(abs(complex(*r["weight"]))*e for r,e in zip(rows,costs))/norm
    margin = study["margin"]+projection["radius"]+remainder
    result = interval(study=dict(study,readings=rows,margin=margin),**options)
    out = dict(base,status=result["status"],receiver=result,shape_error=remainder)
    if residual_phases is None:
        return out
    from .slit_solve import _proposal
    def linearize(row):
        return _field(report,complex(*row["counter"]),row["angle_deg"],int(row["channel"]=="S2"),
                      study["slit_half_deg"],study["offset_limit_deg"],study["gain_error"])
    # The LP sees adjusted channel centers but certifies nothing. Every
    # count already has its own disk, independent of these new weights.
    proposal = _proposal(dict(study,readings=rows),residual_phases,None,linearize)
    if "weighted" not in proposal:
        return dict(out,residual=proposal)
    selected = proposal["weighted"]
    weights = [r["weight"] for r in selected]
    channels = [dict(r,weight=w) for r,w in zip(channels,weights)]
    stats = _readout(selected,channels,settings,zero,noise,drift,center,read,True)
    if shared_axes:
        radius = shared_radius(read,diagnostics,pilot,center,selected,channels,drift,
                               complex(*stats["center"]))
        if radius is not None:
            stats["radius"] = min(radius,stats["radius"])
    for row in selected:
        del row["estimate"]
    norm = fsum(abs(complex(*w)) for w in weights)
    shape = fsum(abs(complex(*w))*e for w,e in zip(weights,costs))/norm
    budget = study["margin"]+stats["radius"]+shape
    replay = interval(study=dict(study,readings=selected,margin=budget),**options)
    audit = dict(weights=weights,projection=stats,shape_error=shape,receiver=replay)
    if replay["status"]=="excluded":
        out["status"] = "excluded"
    return dict(out,residual=audit)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
