"""Direct common-sphere test on calibrated dual-polarization slit counts."""
import json
import sys
from cmath import exp
from math import pi,ulp,sqrt,nextafter,inf,cos,sin,radians
from itertools import product
from . import solve as batch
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


def _edges(report,limits,errors,sign,moment,l1,z,dz):
    """Shared real unit offsets in cosine, one for each annulus edge."""
    a,b = [cos(radians(t)) for t in limits]
    x,d = sign*(a+b)/2,(a-b)/2
    shifts = [radians(e)*sin(radians(t+e)) for t,e in zip(limits,errors)]
    u = complex(*moment["center"])
    drift = d+max(shifts)/2
    for side,shift in zip((1,-1),shifts):
        if not shift:
            continue
        # Linearize T_m at x. Each displacement interpolates with
        # (1+side*u_coord)/2. Its average absolute response <= .5+l1.
        row,cost = [0.],[0.]
        prev,v = 0.,1.
        for m in range(1,len(report["terms"])+1):
            slope = sign*shift*m*v
            row.append(slope*(1+side*u)/2)
            curvature = m*m*(m*m-1)/3
            cost.append(abs(slope)*moment["radius"]/2+
                        shift*curvature*drift*(.5+l1))
            prev,v = v,2*x*v-prev
        # High orders already covered at the actual geometry in the
        # nominal pixel tail. Charge all cross terms with sphere and drive.
        c,r,n,e = _pixel(report,row,cost,0.,0,z,dz)
        yield f"edge_{sign}_{side}",c,abs(r)+abs(n)+e


def _annular(scan,report,directions,radius,error,mode,*,shared_edges=False,forward,backward,annuli_deg,ramps,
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
        edges = []
        if shared_edges:
            edges = list(_edges(report,annuli_deg[j],annular_edge_deg[j],(-1)**j,series[0],
                                meter["l1"],complex(*scan["drive"]["center"]),scan["drive"]["radius"]))
            shift = 0.
        costs = [e+m*m*shift for m,e in enumerate(E)]
        c,r,d,e = _pixel(report,B,costs,1+meter["l1"],0,complex(*scan["drive"]["center"]),
                         scan["drive"]["radius"])
        e += sum(cost for _,_,cost in edges)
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
            offsets = [(tag,(w*t).real) for tag,t,_ in edges]
            planes.append(((w*(y-c)).real-abs(w)*width,(w*r).real,w*d,(label,w*coefficient),*offsets))
        disks.append(dict(observed=field,moments=series,energy=meter))
    return planes,disks


def _children(study):
    """Cover radius halves and index quadrants. Return local-to-parent maps."""
    radius,span = study["radius_nm"],study["radius_error_nm"]
    n,width = complex(*study["n"]),study["index_radius"]
    requests = []
    for i,j,k in product(*[(-1,1) if r else (0,) for r in (span,width,width)]):
        r = radius+i*span/2
        m = n+complex(j,k)*width/2
        # Cover center rounding and include the corners of each index square.
        h = nextafter(span/2+2*ulp(r),inf) if span else 0.
        w = nextafter(width/sqrt(2)+4*(ulp(m.real)+ulp(m.imag)),inf) if width else 0.
        if r<=h or m.imag<w or m.real<=w:
            return None
        requests.append(dict(task="mie",radius_nm=r,n=[m.real,m.imag],
                             wavelength_nm=study["wavelength_nm"],max_order=study["max_order"],
                             counter=dict(amplitude=[0,1]),force_irradiance_W_m2=1,
                             coefficient_range=dict(radius_error_nm=h,index_radius=w)))
    return requests


def _local(study,case,plane):
    b,p,u,v = plane
    q = complex(u,v)
    span,width = study["radius_error_nm"],study["index_radius"]
    sub = case["coefficient_range"]
    if span:
        b -= p*(case["radius_nm"]-study["radius_nm"])/span
        p *= sub["radius_error_nm"]/span
    if width:
        b -= (q*(complex(*case["n"])-complex(*study["n"]))).real/width
        q *= sub["index_radius"]/width
    return b,p,q


def compare(*,family,scans,alpha,matched,error,gain_radius,phases=32,annuli=None,annular_radius=None,
            annular_gain="transfer",refine=False,shared_edges=False):
    """One fixed specimen and gain across all scans. No force or pole data."""
    if type(refine) is not bool:
        raise ValueError("require boolean refine")
    if not isinstance(scans,list) or not scans or type(phases) is not int or phases<4:
        raise ValueError("require nonempty pixel scans and at least four phases")
    if (annuli is None)!=(annular_radius is None) or (annuli is not None and
            (len(annuli)!=len(scans) or not 0<=_real(annular_radius)<1)):
        raise ValueError("require a transfer radius and one annular pair per scan")
    if (annular_gain not in ("transfer","separate","shared")
            or annular_gain!="transfer" and annuli is None
            or annular_gain=="shared" and annular_radius!=gain_radius):
        raise ValueError("shared readout gain requires equal visible and annular radii")
    if type(shared_edges) is not bool or shared_edges and (
            annuli is None or annular_gain=="transfer"
            or any(a["annuli_deg"]!=annuli[0]["annuli_deg"] or
                   a.get("annular_edge_deg")!=annuli[0].get("annular_edge_deg") for a in annuli)):
        raise ValueError("shared edges require matching annuli and readout gain mode")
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
            result = _annular(scan,report,directions,annular_radius,error,annular_gain,shared_edges=shared_edges,**case)
            if result is None:
                return dict(base,status="unresolved",reason="require bounded annular calibration",
                            scores=scores)
            ring.extend(result[0])
            base["annuli"].append(result[1])
        scores.update(annular=_bound(ring,phases),detectors=_bound(one+two+ring,phases),
                      all=_bound(one+two+ring+[(b,p,complex(u,v))],phases))
    excluded = any(r["status"]=="excluded" for r in scores.values())
    if refine:
        requests = _children(study)
        if requests is None:
            base["refinement"] = dict(status="unresolved",reason="child disk outside passive domain")
        else:
            regions = []
            for case,item in zip(requests,batch(requests)):
                sub = item["result"]["standing"]["coefficient_range"]
                details = dict(radius_nm=case["radius_nm"],n=case["n"],**case["coefficient_range"])
                if sub["status"]!="bounded":
                    regions.append(dict(details,status="unresolved",reason="coefficient_range"))
                    continue
                planes = [r for j in (0,1) for s in rows
                          for r in _planes(s,sub,j,directions,gain_radius,error)]
                if annuli is not None:
                    for scan,entry in zip(rows,annuli):
                        extra,_ = _annular(scan,sub,directions,annular_radius,error,annular_gain,shared_edges=shared_edges,**entry)
                        planes.extend(extra)
                detectors = _bound(planes,phases)
                joint = _bound(planes+[_local(study,case,plane)],phases)
                separated = any(s["status"]=="excluded" for s in (detectors,joint))
                regions.append(dict(details,status="excluded" if separated else "unresolved",
                                    detectors=detectors,all=joint))
            complete = len(regions)==len(requests) and all(s["status"]=="excluded" for s in regions)
            excluded |= complete
            base["refinement"] = dict(status="excluded" if complete else "unresolved",regions=regions)
    return dict(base,status="excluded" if excluded else "unresolved",scores=scores)


if __name__=="__main__":
    json.dump(compare(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
