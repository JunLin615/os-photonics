"""Bidirectional diffraction from bounded thin masks in an open background."""
import json
import sys

from .aperture_path import _path
from .aperture_return import _sheets, _check_gap, _mix, _scatter, _reverse
from .finite_aperture import _number, _detector, _flux


def _sum(samples):
    def sample(x,y):
        return tuple(map(sum,zip(*(fn(x,y) for fn in samples))))
    return sample


def _observe(source, emitters, probe):
    geometry = {k:v for k,v in probe.items() if k!="detector"}
    if set(geometry)-{"frame","dx_nm","dy_nm","shape","subcells"}:
        raise ValueError("expected bare probe grid")
    samples = []
    for emitter in emitters:
        _check_gap(emitter["frame"],geometry)
        _path(source=source, **emitter, steps=[geometry], capture=samples.append)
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


def solve(*,source,plane,frame,screens,probes,max_sweeps,tolerance_V_m,rear=None,sensor=None):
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

    def hop(emitter,i):
        target = geometries[i]
        _check_gap(emitter["frame"],target)
        return _path(source=source,**emitter,steps=[target])["steps"][0]["plane"]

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
            # Facets form one terminal boundary. No propagation within it.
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
        for geometry,facet in zip(geometries[count:],sensor):
            if facet["detector"] is None:
                if geometry["shape"] != [1,1]:
                    raise ValueError("midpoint readout requires a single cell")
                obs = _observe(source,emitters,geometry)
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
    json.dumps(result,allow_nan=False)
    return result


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
