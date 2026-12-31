"""Read a saved deformed detector flux map with independently supplied observations."""
from math import fsum, hypot
import json
import sys

from .aperture_camera import _compare
from .finite_aperture import _number, _pair
from .screen_power import _response


def extract(result, *, source, drift=None):
    """Condense a trusted return_surface or converged steady result for offline scoring."""
    if "history" in result:
        if result["status"] != "converged":
            raise ValueError("thermal equilibrium unresolved")
        result = result["optical"]
    if result["status"] != "propagated":
        raise ValueError("missing displaced quadrature")
    reference = result["reference"]
    wavelengths = {mode["id"]: mode["wavelength_nm"] for mode in reference["modes"]}
    if set(wavelengths) != {mode["id"] for mode in result["modes"]}:
        raise ValueError("incomplete displaced modes")
    extra = {}
    if drift is not None:
        cold = result["reference_heat"]["covered_heat"]["cell_edges_m"]
        if "temperature_K" not in result["surface"]:
            raise ValueError("drift requires surface temperature_K")
        area = hypot(*cold[0])*hypot(*cold[1])
        extra["state"] = dict(drift=drift, temperature_K=result["surface"]["temperature_K"][::5],
                              area_strain=[hypot(*a)/area-1 for a in result["area_vectors_m2"]])
    return dict(source=source, **extra, geometry=reference["geometry"],
                samples_per_axis=result["reference_heat"]["footprint_shape"][2],
                modes=[dict(id=m["id"], wavelength_nm=wavelengths[m["id"]], signed_W=m["signed_W"])
                       for m in result["modes"]])


def _drift(state, count, calibration):
    temp, strain, d = state["temperature_K"], state["area_strain"], state["drift"]
    if (set(state) != {"temperature_K","area_strain","drift"}
            or not all(isinstance(a,list) and len(a)==count and all(map(_number,a))
                       for a in (temp,strain)) or min(temp)<0 or min(strain)<=-1):
        raise ValueError("supply temperature and fractional area change at every subcell")
    if (set(d) != {"source","kind","instrument","reference_K","valid_K","valid_area_strain","bands"}
            or d["instrument"]!=calibration["instrument"] or not isinstance(d["source"],str)
            or not d["source"].strip() or d["kind"] not in ("synthetic","measured","fitted")
            or not _number(d["reference_K"]) or not _pair(d["valid_K"])
            or not 0<=d["valid_K"][0]<=d["reference_K"]<=d["valid_K"][1]
            or not _pair(d["valid_area_strain"]) or not -1<d["valid_area_strain"][0]<=0<=d["valid_area_strain"][1]
            or not isinstance(d["bands"],list)):
        raise ValueError("expected matching drift provenance and valid calibration ranges")
    outside = [k for k,(t,e) in enumerate(zip(temp,strain))
               if not (d["valid_K"][0]<=t<=d["valid_K"][1] and d["valid_area_strain"][0]<=e<=d["valid_area_strain"][1])]
    invalid = set(outside)
    factors = {}
    for b in d["bands"]:
        if (set(b)!={"wavelength_nm","per_K","per_area_strain"} or not all(map(_number,b.values()))
                or b["wavelength_nm"]<=0 or b["wavelength_nm"] in factors):
            raise ValueError("supply distinct wavelengths with temperature and area slopes")
        values = [1+b["per_K"]*(t-d["reference_K"])+b["per_area_strain"]*e if k not in invalid else 0.
                  for k,(t,e) in enumerate(zip(temp,strain))]
        if min(values)<0 or not all(map(_number,values)):
            raise ValueError("invalid drift multiplier in declared domain")
        factors[b["wavelength_nm"]] = values
    return factors,outside


def _instrument(source, instrument, calibration, response, observations, criterion):
    from .aperture_return import solve as scatter
    from .camera_heat import steady

    if not isinstance(instrument,dict) or not {"drives","thermal"} <= set(instrument) <= {
            "drives","thermal","drift"} or not isinstance(instrument["drives"],list) or not instrument["drives"]:
        raise ValueError("supply drives, thermal and optional drift")
    result = dict(status="unresolved",returns=[],acceptance=dict(status="unresolved"))
    modes = []
    for drive in instrument["drives"]:
        if (set(drive)!={"id","side","steps","scattering"} or drive["side"] not in ("reflected","transmitted")
                or "receivers" in drive["scattering"]):
            raise ValueError("expected id, side, steps and scattering without receivers")
        fields = scatter(**drive["scattering"])
        result["returns"].append(dict(id=drive["id"],fields=fields))
        if fields["status"]!="converged":
            return dict(result,reason="unresolved_return")
        path = dict(source=drive["scattering"]["source"],steps=drive["steps"],**fields[drive["side"]])
        modes.append(dict(id=drive["id"],path=path))
    case = dict(source=source,modes=modes,calibration=calibration,response=response,observations=None)
    try:
        thermal = steady(case,**instrument["thermal"])
    except ModuleNotFoundError as exc:
        if exc.name!="os_physics":
            raise
        return dict(result,reason="missing_dependency",dependency="os_physics")
    result["thermal"] = thermal
    if thermal["status"]!="converged":
        return dict(result,reason=thermal["reason"])
    inputs = extract(thermal,source=source,drift=instrument.get("drift"))
    inputs.update(calibration=calibration,response=response,observations=observations,criterion=criterion)
    result.update(readout_input=inputs,**solve(**inputs))
    return result


def solve(*, source, calibration, observations, criterion, geometry=None, samples_per_axis=None,
          modes=None, response=None, state=None, instrument=None):
    """Map moved powers to original material pixel IDs with optional calibrated drift."""
    if instrument is not None:
        if any(item is not None for item in (geometry,samples_per_axis,modes,state)):
            raise ValueError("choose instrument or saved powers")
        return _instrument(source,instrument,calibration,response,observations,criterion)
    if not isinstance(geometry,dict):
        raise ValueError("supply geometry with saved powers")
    shape = geometry["shape"]
    if (not isinstance(source,str) or not source.strip() or not _pair(shape) or
            any(type(n) is not int or n<1 for n in [*shape,samples_per_axis])
            or not isinstance(modes,list) or not modes or not isinstance(criterion,dict)):
        raise ValueError("declare flux source, shape, subgrid count, modes and criterion")
    rows,cols = shape
    size = samples_per_axis**2
    gains = _response(calibration,response)
    records, missing, ids = [],[],set()
    factors, outside = {}, []
    if state is not None:
        factors, outside = _drift(state, rows*cols*size, calibration)
    excluded = set(outside)
    for m in modes:
        name, wave, values = m["id"], m["wavelength_nm"], m["signed_W"]
        if (not isinstance(name,str) or not name.strip() or name in ids or not _number(wave)
                or wave<=0 or not isinstance(values,list) or len(values)!=rows*cols*size
                or not all(map(_number,values))):
            raise ValueError("each distinct mode needs a wavelength and one signed W per subcell")
        ids.add(name)
        gain = gains.get(wave)
        if state is not None and wave not in factors:
            gain = None
        if gain is None:
            missing.append(name)
        records.append(dict(id=name,wavelength_nm=wave,relative_DN_per_W=gain))
    signed, equivalent, negative = [], [], []
    for j in range(rows):
        signed.append([])
        equivalent.append([])
        for i in range(cols):
            start = (j*cols+i)*size
            groups = [m["signed_W"][start:start+size] for m in modes]
            back = []
            weighted = []
            for r,g in zip(records,groups):
                nominal = r["relative_DN_per_W"]
                local = factors.get(r["wavelength_nm"])
                for k,power in enumerate(g,start):
                    gain = nominal
                    if local is not None and gain is not None:
                        gain *= local[k]
                    if power < 0 and gain != 0 and r["id"] not in back:
                        back.append(r["id"])
                    if gain is not None:
                        weighted.append(gain*power)
            if back:
                negative.append(dict(row=j,column=i,modes=back))
            signed[j].append(fsum(map(fsum,groups)))
            invalid = bool(excluded) and any(k in excluded for k in range(start,start+size))
            if missing or back or invalid:
                equivalent[j].append(None)
            elif state is None:
                equivalent[j].append(fsum(r["relative_DN_per_W"]*fsum(g) for r,g in zip(records,groups)))
            else:
                equivalent[j].append(fsum(weighted))
    result = dict(source=source, status="partial" if missing or negative or outside else "covered",
                  geometry=geometry, modes=records, missing_modes=missing, backflow=negative,
                  signed_pixel_W=signed, signed_active_W=fsum(map(fsum,signed)),
                  equivalent_pixel_W=equivalent, response=response, samples_per_axis=samples_per_axis)
    if state is not None:
        result.update(state=state, outside_subcells=outside)
    return _compare(result,calibration,observations,criterion)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
