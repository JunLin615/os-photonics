"""Collocate opaque scalar reflectors at registered, oriented material samples."""
from math import hypot

from .aperture_path import _path, _screen
from .aperture_patches import solve
from .finite_aperture import _pair
from ._visibility import _cross


def reflect(path, spec, surface, areas, absorption, mesh, blockers=(), blocker_absorption=0):
    if ((set(spec)-{"radiation"}) - ({"blocker_r"} if blockers else set()) != {"source","r","screens","max_sweeps","tolerance_V_m"}
            or not _pair(spec["r"]) or not isinstance(spec["source"],str)
            or not spec["source"].strip()):
        raise ValueError("declare reflector source, complex r, screens and sweep controls")
    if abs(complex(*spec["r"]))**2 + absorption > 1+1e-12:
        raise ValueError("reflection plus independent absorption exceeds unity")
    steps = path["steps"]
    plane, frame = path["plane"],path["frame"]
    if len(steps)>1:
        stop = _path(**path,stop_before_last=True)["steps"][-1]
        plane,frame = stop["plane"],stop["frame"]
    plane = _screen(plane,steps[-1])
    facets = []
    for i,area in enumerate(areas):
        center,a,b,c,d = surface["deformed_m"][5*i:5*i+5]
        tangent = [(q-p+r-s)/2 for p,q,r,s in zip(a,b,c,d)]
        width = hypot(*tangent)
        size = hypot(*area)
        u = [x/width for x in tangent]
        v = _cross([x/size for x in area],u)
        chart = dict(origin_nm=[x*1e9 for x in center],u=u,v=v)
        screen = dict(frame=chart,shape=[1,1],dx_nm=width*1e9,dy_nm=size/width*1e9,
                      r=spec["r"],t=[0,0],subcells=steps[-1].get("subcells",1))
        facets.append(dict(screen=screen,detector=None))
    if blockers:
        r = spec.get("blocker_r",[0,0])
        if not _pair(r) or abs(complex(*r))**2 + blocker_absorption > 1+1e-12:
            raise ValueError("invalid blocker reflection or absorption")
        for center,area in blockers:
            size = hypot(*area)
            normal = [x/size for x in area]
            axis = min(([1,0,0],[0,1,0],[0,0,1]),key=lambda a:abs(sum(x*y for x,y in zip(normal,a))))
            tangent = _cross(axis,normal)
            u = [x/hypot(*tangent) for x in tangent]
            chart = dict(origin_nm=center,u=u,v=_cross(normal,u))
            pitch = size**.5*1e9
            screen = dict(frame=chart,shape=[1,1],dx_nm=pitch,dy_nm=pitch,
                          r=r,t=[0,0],subcells=steps[-1].get("subcells",1))
            facets.append(dict(screen=screen,detector=None))
    report = solve(source=spec["source"],plane=plane,frame=frame,screens=spec["screens"],
                   probes=[],radiation=spec.get("radiation"),sensor=facets,sensor_mesh=mesh,max_sweeps=spec["max_sweeps"],
                   tolerance_V_m=spec["tolerance_V_m"])
    if blockers:
        report["blocker_incident"] = report["sensor_incident"][len(areas):]
        report["sensor_incident"] = report["sensor_incident"][:len(areas)]
    report["specification"] = spec
    return report
