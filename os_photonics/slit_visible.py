"""Direct common-sphere test on calibrated dual-polarization slit counts."""
import json
import sys
from cmath import exp
from math import pi
from .complex_gain import _real
from .slit_counter import calibrate,cycle
from .slit_common import _bound
from .slit_family import _basis,_coefficients
from .slit_pole_ports import mask_bounds,_pole,_energy
from .slit_annuli import _basis as annular_basis,_geometry
from .slit_reference import _disk
from .slit_response_matrix import _operator,calibrate_pixels


def _pixel(report,response,errors,mass,j,z,radius):
    """Affine field at this pixel with response and drive remainder."""
    center = r = d = 0j
    rem = mass*report["amplitude_tail"]*(1+abs(z)+radius)
    for term,basis in zip(report["terms"],_basis(len(report["terms"]))):
        for k,name in enumerate(("a","b")):
            f = term[name]
            c,x,u = (complex(*f[t]) for t in ("center","radius","index"))
            coeff = basis[k^j]
            weight = sum(v*w for v,w in zip(coeff,response))
            defect = sum(abs(v)*e for v,e in zip(coeff,errors))
            phase = 1+(-1)**(term["l"]+1+k)*z
            w = weight*phase
            center += w*c
            r += w*x
            d += w*u
            change = abs(phase)*defect+radius*(abs(weight)+defect)
            rem += abs(w)*f["error"]+change*(abs(c)+abs(x)+abs(u)+f["error"])
    return center,r,d,rem


def _scan(*,source,wavelength_nm,irradiance_W_m2,readings,pilots,mask_monitor,drive,alpha,
          matched,stationary,ideal_steps,independent_poisson,field_margin,half_deg):
    n = len(readings)
    m = len(mask_monitor["frames"])
    cells = 4*n*(m+1)
    allocations = cells+4*n+2*m+4
    if (not 1e-12*allocations<=_real(alpha)<1 or len(pilots)!=n or _real(field_margin)<0
            or _real(half_deg)<0 or _real(wavelength_nm)<=0 or _real(irradiance_W_m2)<=0):
        raise ValueError("invalid scales, risk or pixel count")
    risk = alpha/allocations
    beam = calibrate(**drive,alpha=4*risk,command=[1,0])
    if beam["status"]!="bounded":
        return beam
    masks = mask_bounds(**mask_monitor,alpha=2*m*risk)
    if masks["status"]!="bounded":
        return masks
    result = calibrate_pixels(source=source,edges=None,pilots=pilots,alpha=cells*risk,
                              ideal_steps=ideal_steps,stationary=stationary,
                              independent_poisson=independent_poisson,matched=matched,
                              flat_bins=False,pixel_masks=masks["pixel_masks"])
    if result["status"]!="bounded":
        return result
    angles = result["response"]["angles"]
    if [row["angle_deg"] for row in readings]!=angles or half_deg>min(angles[0],180-angles[-1]):
        raise ValueError("require matching calibrated angles with slits inside [0,180]")
    rows = []
    for row in readings:
        values = {}
        for key in ("S1","S2"):
            v,e = _disk(row[key],risk,source)
            values[key] = dict(center=[v.real,v.imag],radius=e+field_margin)
        rows.append(values)
    return dict(status="bounded",drive=beam,response=result["response"],readings=rows,
                masks=masks,source=source,alpha=alpha,half_deg=half_deg)


def _planes(scan,report,j,directions,gain_radius,error):
    z = complex(*scan["drive"]["center"])
    model = scan["response"]
    key = ("S1","S2")[j]
    B,info = _operator(model["angles"],scan["half_deg"],0.,len(report["terms"]),**model[key])
    for row,basis in zip(scan["readings"],B):
        c,r,d,e = _pixel(report,basis,info["mode_errors"],info["mass_bound"],j,
                         z,scan["drive"]["radius"])
        y = complex(*row[key]["center"])
        width = error+e+(1+gain_radius)*row[key]["radius"]
        # Model + discrepancy = (1+gain_delta) times the measured field.
        for w in directions:
            yield ((w*(y-c)).real-abs(w)*width,(w*r).real,w*d,("gain",-gain_radius*w*y))


def _annular(scan,report,directions,radius,error,mode,*,forward,backward,annuli_deg,ramps,
             legendre,annular_power,field_margin,alpha,annular_edge_deg=((0,0),(0,0))):
    """Coherent annular means in pilot units, retaining one sample transfer."""
    order = len(report["terms"])
    source = scan["source"]
    risk = alpha/(4*(5+len(legendre)))
    if (not 1e-12<=risk<1 or not 0<=len(legendre)<=63 or _real(field_margin)<0
            or len(annuli_deg)!=2 or len(annular_edge_deg)!=2):
        raise ValueError("invalid annular geometry, margin or risk")
    planes = []
    disks = []
    for j,(key,port) in enumerate((("forward",forward),("backward",backward))):
        field = _pole(port,risk,source,True)
        if field is None:
            return None
        field["radius"] += field_margin
        series = [_pole(dict(port,signal=p[key]),risk,source,True) for p in [ramps,*legendre]]
        meter = _energy(port,annular_power[key],risk,source,series)
        if meter["status"]!="bounded":
            return None
        response = annular_basis(order,annuli_deg[j],(-1)**j,series,meter["energy"][1])
        if response is None:
            return None
        B,E = response
        shift = _geometry(annuli_deg[j],annular_edge_deg[j],meter["l1"])
        costs = [e+m*m*shift for m,e in enumerate(E)]
        c,r,d,e = _pixel(report,B,costs,1+meter["l1"],0,complex(*scan["drive"]["center"]),
                         scan["drive"]["radius"])
        y = complex(*field["center"])
        if mode=="transfer":
            # Observed = (1+transfer) * (model + discrepancy).
            width = field["radius"]+(1+radius)*(e+error)+radius*(abs(r)+abs(d))
            coefficient = radius*c
        else:
            # Model + discrepancy = (1+gain_delta) * observed.
            width = error+e+(1+radius)*field["radius"]
            coefficient = -radius*y
        label = "gain" if mode=="shared" else "annulus"
        for w in directions:
            planes.append(((w*(y-c)).real-abs(w)*width,(w*r).real,w*d,(label,w*coefficient)))
        disks.append(dict(observed=field,moments=series,energy=meter))
    return planes,disks


def compare(*,family,scans,alpha,matched,error,gain_radius,phases=32,annuli=None,annular_radius=None,
            annular_gain="transfer"):
    """One fixed specimen and gain across all scans. No force or pole data."""
    if not isinstance(scans,list) or not scans or type(phases) is not int or phases<4:
        raise ValueError("require nonempty pixel scans and at least four phases")
    if (annuli is None)!=(annular_radius is None) or (annuli is not None and
            (len(annuli)!=len(scans) or not 0<=_real(annular_radius)<1)):
        raise ValueError("require a transfer radius and one annular pair per scan")
    if (annular_gain not in ("transfer","separate","shared")
            or annular_gain!="transfer" and annuli is None
            or annular_gain=="shared" and annular_radius!=gain_radius):
        raise ValueError("shared readout gain requires equal visible and annular radii")
    extra = sum(_real(a["alpha"]) for a in annuli) if annuli is not None else 0
    if (not 0<_real(alpha)<1 or _real(error)<0 or not 0<=_real(gain_radius)<1 or
            extra+_real(family["alpha"])+sum(_real(s["alpha"]) for s in scans)>_real(alpha)):
        raise ValueError("invalid risk, gain or discrepancy")
    config = family["slit"]["receiver"]
    study = config["study"]
    if matched is not True or any(_real(s["wavelength_nm"])!=_real(study["wavelength_nm"]) or
            _real(s["irradiance_W_m2"])!=_real(config["irradiance_W_m2"]) for s in scans):
        return dict(status="unresolved",reason="require common sphere, illumination scale and gain")
    original = cycle(**family)
    plane = original.get("slit",{}).get("receiver",{}).get("projection_plane")
    rows = [_scan(**s) for s in scans]
    base = dict(alpha=alpha,family=original,scans=rows)
    if plane is None or any(s["status"]!="bounded" for s in rows):
        return dict(base,status="unresolved",reason="need bounded cycle, monitors and calibration")
    report = _coefficients(**{k:study[k] for k in ("wavelength_nm","radius_nm","n",
                                                  "max_order","radius_error_nm","index_radius")})
    directions = [exp(2j*pi*k/phases) for k in range(phases)]
    one,two = [[r for s in rows for r in _planes(s,report,j,directions,gain_radius,error)]
               for j in (0,1)]
    b,p,u,v = plane
    scores = dict(S1=_bound(one,phases),S2=_bound(two,phases),both=_bound(one+two,phases),
                  joint=_bound(one+two+[(b,p,complex(u,v))],phases))
    if annuli is not None:
        ring = []
        base["annuli"] = []
        for scan,case in zip(rows,annuli):
            result = _annular(scan,report,directions,annular_radius,error,annular_gain,**case)
            if result is None:
                return dict(base,status="unresolved",reason="require bounded annular calibration",
                            scores=scores)
            ring.extend(result[0])
            base["annuli"].append(result[1])
        scores.update(annular=_bound(ring,phases),detectors=_bound(one+two+ring,phases),
                      all=_bound(one+two+ring+[(b,p,complex(u,v))],phases))
    excluded = any(r["status"]=="excluded" for r in scores.values())
    return dict(base,status="excluded" if excluded else "unresolved",scores=scores)


if __name__=="__main__":
    json.dump(compare(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
