"""Raw calibrated slit and absolute pole interferograms for spherical scans."""
import json
import sys
from math import sqrt,fsum
from .slit_energy import monitor
from .complex_gain import _real,_pair
from .slit_reference import _disk
from .slit_response_matrix import calibrate_pixels
from .slit_anchors import infer


def _pole(port,risk,source,shared):
    if set(port)!={"blank","pilot","input","signal"}:
        raise ValueError("require signal, blank, pilot and injected complex input")
    p = complex(*_pair(port["input"]))
    if not abs(p)>0:
        raise ValueError("zero calibration input")
    a,da = _disk(port["signal"],risk,source)
    b,db = _disk(port["blank"],risk,source)
    c,dc = _disk(port["pilot"],risk,source)
    if abs(c-b)<=dc+db:
        return None
    # a = h*S + b, c = h*p + b. For q=(a-b)/(c-b), the numerator
    # of the perturbation of q contains (q-1)*delta_b just once.
    q = (a-b)/(c-b)
    weight = abs(q-1) if shared else abs(q)+1
    r = abs(p)*(da+weight*db+abs(q)*dc)/(abs(c-b)-dc-db)
    v = p*q
    return dict(center=[v.real,v.imag],radius=r)


def _energy(port,power,risk,source,moments):
    # Reuse the same blank/pilot disks, hence the same confidence event.
    b,db = _disk(port["blank"],risk,source)
    c,dc = _disk(port["pilot"],risk,source)
    p = abs(complex(*_pair(port["input"])))
    low,high = (abs(c-b)-db-dc)/p,(abs(c-b)+db+dc)/p
    if low<=0:
        return dict(status="unresolved",reason="pole gain may vanish")
    result = monitor(**power,risk=2*risk)
    if result["status"]!="bounded":
        return result
    a,z = result["energy"]
    upper = z/low**2
    required = fsum([1.]+[(2*j+1)*max(0.,abs(complex(*m["center"]))-m["radius"])**2
                          for j,m in enumerate(moments,1)])
    report = dict(gain_abs=[low,high],energy=[a/high**2,upper],required=required)
    if upper<required:
        return dict(report,status="incompatible",reason="insufficient annular energy")
    return dict(report,status="bounded",l1=sqrt(upper-1))


def mask_bounds(*,frames,transfer,common_masks,source,alpha):
    """L2 mask error from a matched difference port, including reference mismatch."""
    if (len(frames) not in (2,3) or len(transfer)!=len(frames) or any(_real(v)<0 for v in transfer)
            or not isinstance(source,str) or not source.strip()
            or not 2*len(frames)*1e-12<=_real(alpha)<1):
        raise ValueError("expected two or three matched mask records, transfer bounds and risk")
    if common_masks is not True:
        return dict(status="unresolved",reason="require shared masks across visible pixels")
    reports = []
    for frame in frames:
        item = monitor(**frame,risk=alpha/(2*len(frames)))
        if item["status"]!="bounded":
            return item
        reports.append(item["energy"])
    limits = [sqrt(hi)+shift for (lo,hi),shift in zip(reports,transfer)]
    return dict(status="bounded",source=source,alpha=alpha,energy=reports,pixel_masks=limits)


def solve(**case):
    """All counts use ideal balanced quadratures and calibrated dimensionless units."""
    return _solve(None,**case)


def _solve(common, /, *,source,readings,forward,backward,pilots,edges,alpha,matched,flat_bins,
          ideal_steps,stationary,independent_poisson,shared_blank=True,field_margin=0.,
          annuli_deg=None,ramps=None,annular_power=None,legendre=(),drive=None,radial_envelope=None,
          pool_energy=False,pixel_masks=None,mask_monitor=None,**scan):
    """All counts use ideal balanced quadratures and calibrated dimensionless units."""
    if type(shared_blank) is not bool or _real(field_margin)<0:
        raise ValueError("expected shared_blank boolean and nonnegative field margin")
    n = len(readings)
    extra = 0
    if mask_monitor is not None:
        if pixel_masks is not None or edges is not None or flat_bins:
            raise ValueError("use mask monitoring with nonflat visible pixels and no external limits")
        count = len(mask_monitor["frames"])
        if count not in (2,3):
            raise ValueError("expected two or three mask monitors")
        extra = 2*count
    else:
        count = len(pixel_masks) if pixel_masks is not None else len(edges)-1
    cells = 4*n*(count+int(not flat_bins))
    if ramps is not None and (annuli_deg is None or set(ramps)!={"forward","backward"}
                              or "annular_moments" in scan):
        raise ValueError("expected two independent annular ramp frames")
    if annular_power is not None and (annuli_deg is None or set(annular_power)!={"forward","backward"}
                                     or "annular_l1" in scan):
        raise ValueError("choose two annular power frames or external L1 bounds")
    if (len(legendre)>63 or any(set(v)!={"forward","backward"} for v in legendre)
            or legendre and (ramps is None or annular_power is None)
            or "annular_basis" in scan):
        raise ValueError("higher Legendre pilots require ramps and matched power")
    allocations = 4*n+12+cells+extra+4*(len(legendre)+int(ramps is not None)+int(annular_power is not None))
    if drive is not None:
        if "counter" in scan or "counter_radius" in scan:
            raise ValueError("choose a drive monitor or an external counter disk")
        allocations += 4
    if len(pilots)!=n or not 1e-12*allocations<=_real(alpha)<1:
        raise ValueError("invalid pilot count or family risk")
    risk = alpha/allocations
    masks = None
    if mask_monitor is not None:
        masks = mask_bounds(**mask_monitor,alpha=extra*risk)
        if masks["status"]!="bounded":
            return masks
        pixel_masks = masks["pixel_masks"]
    result = calibrate_pixels(source=source,edges=edges,pilots=pilots,alpha=cells*risk,
                              ideal_steps=ideal_steps,stationary=stationary,
                              independent_poisson=independent_poisson,matched=matched,
                              flat_bins=flat_bins,pool_energy=pool_energy,pixel_masks=pixel_masks)
    if result["status"]!="bounded":
        return result
    base = dict(source=source,alpha=alpha,allocations=allocations,calibration=result)
    if masks is not None:
        base["mask_monitor"] = masks
    if drive is not None:
        from .slit_counter import calibrate
        beam = calibrate(**drive,alpha=4*risk,command=[1,0])
        base["drive"] = beam
        if beam["status"]!="bounded":
            return dict(base,status=beam["status"],reason=beam["reason"])
        if common is not None:
            base["drive"] = beam = dict(beam,**common)
        scan.update(counter=beam["center"],counter_radius=beam["radius"])
    if radial_envelope is not None:
        if "amplitude_tail" in scan:
            raise ValueError("choose a radial envelope or external amplitude tail")
        from .slit_tail import bound
        tail = bound(**radial_envelope,wavelength_nm=scan["wavelength_nm"],order=scan["order"],
                     counter=scan["counter"],counter_radius=scan.get("counter_radius",0.))
        base["tail"] = tail
        if tail["status"]!="bounded":
            return dict(base,status=tail["status"],reason=tail["reason"])
        scan["amplitude_tail"] = tail["amplitude"]
    moments = []
    for key,port in (("forward",forward),("backward",backward)):
        disk = _pole(port,risk,source,shared_blank)
        if disk is None:
            return dict(base,status="unresolved",reason="pole response may vanish")
        disk["radius"] += field_margin
        base[key] = disk
        if ramps is not None:
            moments.append(_pole(dict(port,signal=ramps[key]),risk,source,shared_blank))
    if ramps is not None:
        scan["annular_moments"] = base["annular_moments"] = moments
    if annular_power is not None:
        base["annular_energy"] = {}
        scan["annular_l1"] = []
        basis = []
        for i,(key,port) in enumerate((("forward",forward),("backward",backward))):
            series = [moments[i]] if moments else []
            for pilot in legendre:
                series.append(_pole(dict(port,signal=pilot[key]),risk,source,shared_blank))
            item = _energy(port,annular_power[key],risk,source,series)
            base["annular_energy"][key] = item
            if item["status"]!="bounded":
                return dict(base,status=item["status"],reason=item["reason"])
            scan["annular_l1"].append(item["l1"])
            basis.append(dict(energy=item["energy"][1],disks=series))
        if legendre:
            del scan["annular_l1"],scan["annular_moments"]
            scan["annular_basis"] = base["annular_basis"] = basis
    rows = []
    for row in readings:
        if set(row)!={"angle_deg","S1","S2"}:
            raise ValueError("expected two four-step frames at each angle")
        item = dict(angle_deg=row["angle_deg"])
        for key in ("S1","S2"):
            v,e = _disk(row[key],risk,source)
            item[key] = dict(center=[v.real,v.imag],radius=e+field_margin)
        rows.append(item)
    settings = dict(scan,source=source,readings=rows,response=result["response"],
                    forward=base["forward"],backward=base["backward"])
    if annuli_deg is None:
        out = infer(**settings)
    else:
        from .slit_annuli import solve as annular
        out = annular(annuli_deg=annuli_deg,**settings)
    return dict(base,status=out["status"],readings=rows,force=out)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
