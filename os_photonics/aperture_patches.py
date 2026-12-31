"""Bidirectional diffraction from bounded thin masks in an open background."""
import json
from .aperture_path import _basis, _dot
import sys

from .aperture_path import _path
from .aperture_return import _sheets, _check_gap, _mix, _scatter, _reverse
from .finite_aperture import _number, _detector, _flux


def _sum(samples):
    def sample(x,y):
        return tuple(map(sum,zip(*(fn(x,y) for fn in samples))))
    return sample


def _observe(source, emitters, probe, mask=None, peers=()):
    geometry = {k:v for k,v in probe.items() if k!="detector"}
    if set(geometry)-{"frame","dx_nm","dy_nm","shape","subcells"}:
        raise ValueError("expected bare probe grid")
    samples = []
    for i,emitter in enumerate([*emitters,*peers]):
        target = geometry
        if i < len(emitters):
            _check_gap(emitter["frame"],geometry)
        else:
            target = dict(geometry,subcells=1)
        _path(source=source, **emitter, steps=[target], capture=samples.append,
              visibility=mask(emitter) if mask else None)
    sample = _sum(samples)
    ny,nx = geometry["shape"]
    grid = [[sample(i*geometry["dx_nm"],j*geometry["dy_nm"]) for i in range(nx)] for j in range(ny)]

    def components(offset):
        return {axis:[[[s[i].real,s[i].imag] for s in row] for row in grid]
                for i,axis in enumerate("xyz",offset)}

    data = dict(geometry=geometry, E_V_m=components(0), H_A_m=components(3),
                flux_W_m2=[[_flux(*s) for s in row] for row in grid])
    if "detector" in probe:
        data["detector"] = _detector(probe["detector"],sample,sample)
    return data


def solve(*,source,plane,frame,screens,probes,max_sweeps,tolerance_V_m,rear=None,sensor=None,sensor_mesh=None,radiation=None):
    """Each probe gives a gap index, counting the number of preceding screens."""
    count = len(screens)
    if sensor is not None:
        if (rear is not None or not isinstance(sensor,list) or not sensor or
                any(set(facet)!={"screen","detector"} for facet in sensor)):
            raise ValueError("use a front drive and nonempty sensor facets with screen and detector")
        screens = [*screens,*(facet["screen"] for facet in sensor)]
    if (type(max_sweeps) is not int or max_sweeps<1 or not screens or (not probes and not sensor)
            or not _number(tolerance_V_m) or tolerance_V_m<0 or "ex" not in plane):
        raise ValueError("require vector drive, patches, probes and valid sweep limits")
    if rear is not None:
        other = rear["plane"]
        if ("ex" not in other or other["wavelength_nm"]!=plane["wavelength_nm"]
                or other.get("n",1)!=plane.get("n",1)):
            raise ValueError("rear vector drive must share medium and wavelength")
    geometries,coeff,films = _sheets(plane,screens)
    primary = dict(plane=plane,frame=frame)
    n = len(screens)

    links = [[] for _ in range(n)]
    masks = {}
    if sensor_mesh is not None:
        from ._visibility import visibility
        if (not sensor or probes or any(f["detector"] is not None or
                f["screen"]["shape"]!=[1,1] or f["screen"].get("t")!=[0,0] for f in sensor)):
            raise ValueError("mesh coupling requires opaque midpoint facets without probes")
        clearance = sensor_mesh["clearance_m"]
        if not _number(clearance) or clearance<=0:
            raise ValueError("positive mesh clearance required")
        for i in range(count,n):
            a = geometries[i]["frame"]
            for j in range(count,n):
                b = geometries[j]["frame"]
                delta = [x-y for x,y in zip(a["origin_nm"],b["origin_nm"])]
                # Both centres must see the front of the other patch.
                if (_dot(delta,_basis(a)[2])>clearance*1e9 and
                        _dot(delta,_basis(b)[2]) < -clearance*1e9):
                    links[i].append(j)

    def mask(emitter):
        if sensor_mesh is None:
            return None
        chart = emitter["frame"]
        key = tuple(tuple(chart[k]) for k in ("origin_nm","u","v"))
        if key not in masks:
            masks[key] = visibility(dict(frame=chart,steps=[{}]),**sensor_mesh)
        return masks[key][0]

    def hop(emitter,i,peer=False):
        target = geometries[i]
        if peer:
            target = dict(target,subcells=1)
        else:
            _check_gap(emitter["frame"],target)
        return _path(source=source,**emitter,steps=[target],visibility=mask(emitter))["steps"][0]["plane"]

    front = [hop(primary,i) for i in range(n)]
    back = [hop(rear,i) if rear else _mix(front[i],0) for i in range(n)]
    forward,reverse = front,back
    history = []

    def scatter():
        plus,minus = [],[]
        for f,b,(t,r,u,v),g in zip(forward,reverse,coeff,geometries):
            # Subtract unperturbed continuation once on each side. The
            # incident field already reaches every other patch directly.
            p = _mix(_scatter(f,b,t,r),1,f,-1)
            m = _mix(_scatter(f,b,u,v),1,b,-1)
            plus.append(dict(plane=p,frame=g["frame"]))
            minus.append(_reverse(m,g["frame"]))
        return plus,minus

    for _ in range(max_sweeps):
        plus,minus = scatter()
        next_f,next_b = front.copy(),back.copy()
        for i in range(n):
            for j in links[i]:
                next_f[i] = _mix(next_f[i],1,hop(minus[j],i,peer=True),1)
            for j in range(min(i,count)):
                next_f[i] = _mix(next_f[i],1,hop(plus[j],i),1)
                next_b[j] = _mix(next_b[j],1,hop(minus[i],j),1)
        change = max(abs(complex(*p)) for a,b in zip(forward+reverse,next_f+next_b)
                     for key in ("ex","ey") for row in _mix(a,1,b,-1)[key] for p in row)
        history.append(change)
        forward,reverse = next_f,next_b
        if change<=tolerance_V_m:
            break
    plus,minus = scatter()
    observations = []
    for probe in probes:
        i = probe["gap"]
        if type(i) is not int or not 0<=i<=count:
            raise ValueError("invalid probe gap")
        emitters = [primary]+plus[:i]+minus[i:]+([rear] if rear else [])
        observations.append(_observe(source,emitters,{k:v for k,v in probe.items() if k!="gap"}))
    result = dict(source=source,status="converged" if change<=tolerance_V_m else "unresolved",
                  residual_V_m=history,tolerance_V_m=tolerance_V_m,films=films,
                  incident_front=forward,incident_back=reverse,observations=observations)
    if sensor is not None:
        emitters = [primary]+plus[:count]
        readings = []
        for i,(geometry,facet) in enumerate(zip(geometries[count:],sensor),count):
            if facet["detector"] is None:
                if geometry["shape"] != [1,1]:
                    raise ValueError("midpoint readout requires a single cell")
                obs = _observe(source,emitters,geometry,mask,[minus[j] for j in links[i]])
                obs["midpoint_W"] = obs["flux_W_m2"][0][0]*geometry["dx_nm"]*geometry["dy_nm"]*1e-18
                readings.append(obs)
                continue
            obs = _observe(source,emitters,dict(geometry,detector=facet["detector"]))
            d = obs["detector"]
            rows,cols = d["shape"]
            for k,size,num,cells in ((0,geometry["dx_nm"],cols,geometry["shape"][1]),
                                     (1,geometry["dy_nm"],rows,geometry["shape"][0])):
                radius = ((num-1)*d["pitch_nm"][k]+d["active_nm"][k])/2
                center = d["center_nm"][k]
                if center-radius < -.5*size or center+radius > (cells-.5)*size:
                    raise ValueError("active pixels must lie on their sensor facet")
            readings.append(obs)
        result.update(sensor_incident=readings,first_sensor_index=count)
    if sensor_mesh is not None:
        result.update(sensor_links=[[j-count for j in row] for row in links[count:]],
                      visibility={k:sum(stats[k] for _,stats in masks.values())
                                  for k in ("tested","blocked")}, clearance_m=clearance)
    if radiation is not None:
        from ._radiation import open_power, local_sheet, angular_sheet
        from math import fsum
        if rear is not None or not isinstance(radiation,dict) or set(radiation)-{"screen_fft_shapes"}!={"polar","azimuth"}:
            raise ValueError("radiation requires one drive and polar, azimuth counts")
        options = radiation.copy()
        shapes = options.pop("screen_fft_shapes",[None]*count)
        if not isinstance(shapes,list) or len(shapes)!=count:
            raise ValueError("supply one FFT shape or null per upstream screen")
        budget = open_power(primary,plus+minus,**options)
        sheets = []
        for f,b,(t,r,u,v) in zip(forward,reverse,coeff[:count]):
            shape = shapes[len(sheets)]
            args = f,b,_scatter(f,b,t,r),_scatter(f,b,u,v)
            sheets.append(local_sheet(*args) if shape is None else angular_sheet(*args,shape))
        result["radiation"] = dict(budget,upstream=sheets,
                                   screen_loss_W=fsum(s["signed_loss_W"] for s in sheets))
    json.dumps(result,allow_nan=False)
    return result


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
