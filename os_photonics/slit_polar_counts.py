"""Raw four-step receiver and counter-wave frames to direct polar force."""
import json
import sys
from .complex_gain import _real
from .slit_energy import monitor as intensity
from .slit_axes import calibrate,shared_reader
from .slit_counter import calibrate as incident
from .slit_polar import _infer,nodes


def solve(*,source,readings,axes,monitor,alpha,stationary,independent_poisson,
          wavelength_nm,irradiance_W_m2,half_deg,amplitude_tail,margin_N,gain_radius=0.,
          field_margin=0.,targets=(),response=None,power=None,phase_monitor=None,detector=None,
          pointing_deg=0.,differential_deg=0.,spot=None,order=None):
    """Use an independent +i monitor and common calibrated quadratures."""
    nodes(len(readings)-1)
    knots = 1+int("end" in axes)+int("middle" in axes)
    allocations = 4*(len(readings)+knots+1)
    if power is not None:
        allocations += 4
    if phase_monitor is not None:
        allocations += 4
    if detector is not None:
        if response is not None:
            raise ValueError("choose a response or matched detector pilots")
        extra = 2*(len(detector["pilots"])+1)
        allocations += extra
    if spot is not None:
        allocations += 2*len(spot["ports"]) if "ports" in spot else 4
    if not 1e-12*allocations<=_real(alpha)<1 or _real(field_margin)<0:
        raise ValueError("invalid risk or detector-field margin")
    if stationary is not True or independent_poisson is not True:
        return dict(status="unresolved",reason="require stationary independent Poisson frames")
    risk = alpha/allocations
    read,report = calibrate(axes,risk,source)
    base = dict(source=source,alpha=alpha,allocations=allocations,axes=report)
    if read is None:
        return dict(base,status="unresolved",reason=report["reason"])
    beam = incident(**monitor,alpha=4*risk,command=[0,1])
    if beam["status"]!="bounded":
        return dict(base,status="unresolved",reason=beam["reason"])
    base["monitor"] = beam
    if power is not None:
        if set(power)!={"reference","detector","same_field"} or power["same_field"] is not True:
            return dict(base,status="unresolved",reason="require matched power calibration")
        signals = [intensity(**power[k],risk=risk) for k in ("reference","detector")]
        for value in signals:
            if value["status"]!="bounded":
                return dict(base,**value)
        (p,q),(u,v) = [s["energy"] for s in signals]
        if u<=0:
            return dict(base,status="unresolved",reason="detector calibration power may vanish")
        base["gain_power"] = [p/v,q/u]
    if phase_monitor is not None:
        from cmath import phase
        from math import asin
        reference = incident(**phase_monitor,alpha=4*risk,command=[1,0])
        if reference["status"]!="bounded":
            return dict(base,status="unresolved",reason=reference["reason"])
        # The ratio is g times an unknown positive throughput.
        value = complex(*reference["center"])
        base["phase_ratio"] = reference
        base["gain_phase"] = [phase(value),asin(reference["radius"]/abs(value))]
    if detector is not None:
        from .slit_response_matrix import calibrate as measure
        result = measure(**detector,angles=nodes(len(readings)-1),alpha=extra*risk)
        base["detector"] = result
        if result["status"]!="bounded":
            return dict(base,status=result["status"],reason=result["reason"])
        response = result["response"]
    center_deg = 0.
    if spot is not None:
        from . import slit_spot
        locate = slit_spot.profile if "ports" in spot else slit_spot.calibrate
        result = locate(**spot,prior_deg=pointing_deg,risk=risk)
        base["spot"] = result
        if result["status"]!="bounded":
            return dict(base,status=result["status"],reason=result["reason"])
        lo,hi = result["offset_deg"]
        center_deg = (lo+hi)/2
        pointing_deg = (hi-lo)/2
    transfer = shared_reader(read,report)
    shared = {"S1":[],"S2":[]}
    disks = []
    for row in readings:
        if set(row)!={"angle_deg","S1","S2"}:
            raise ValueError("expected a pair of four-step fields per polar angle")
        out = dict(angle_deg=row["angle_deg"])
        for channel in shared:
            x,e = read(row[channel])
            term = transfer(row[channel])
            term.rem += field_margin
            shared[channel].append(term)
            out[channel] = dict(center=[x.real,x.imag],radius=e+field_margin)
        disks.append(out)
    a,b = beam["center"]
    settings = dict(order=order,center_deg=center_deg,pointing_deg=pointing_deg,differential_deg=differential_deg,
                    gain_phase=base.get("gain_phase"),gain_power=base.get("gain_power"),source=source,wavelength_nm=wavelength_nm,irradiance_W_m2=irradiance_W_m2,
                    half_deg=half_deg,response=response,readings=disks,counter=[-b,a],counter_radius=beam["radius"],
                    amplitude_tail=amplitude_tail,margin_N=margin_N,gain_radius=gain_radius)
    independent = _infer(None,**settings)
    if "conditional_N" not in independent:
        return dict(base,readings=disks,**independent)
    if detector is not None:
        base["separate_detector"] = _infer(shared,**settings)
        settings["common_detector"] = True
    if targets:
        base["predictions"] = [dict(target=t,independent=_infer(None,**settings,target=t),
                                    shared=_infer(shared,**settings,target=t)) for t in targets]
    return dict(base,status="bounded",readings=disks,independent=independent,
                shared=_infer(shared,**settings))


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
