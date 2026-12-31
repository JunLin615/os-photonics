"""Last-hop heat quadrature on opaque, inward-wound triangular faces."""
from math import fsum
from ._visibility import _sub, _cross, visibility
from .aperture_path import _basis, _dot


def samples(spec, nodes, triangles, displacement, frame):
    faces, m = spec["indices"], spec["subdivisions"]
    if (not isinstance(faces,list) or not faces or
            any(type(i) is not int or not 0 <= i < len(triangles) for i in faces)
            or len(set(faces)) != len(faces) or type(m) is not int or m < 1):
        raise ValueError("supply distinct blocker triangle indices and positive subdivisions")
    basis = _basis(frame)
    for index in faces:
        vertices = triangles[index]
        moved = [[x+d for x,d in zip(nodes[i],displacement[i])] for i in vertices]
        a,b,c = moved
        area = _cross(_sub(b,a),_sub(c,a))
        vector = [_dot(axis,area)/(2*m*m) for axis in basis]
        for i in range(m):
            for j in range(m-i):
                # Barycentric centroids of upright and inverted subtriangles.
                for offset in ([1,2] if i+j < m-1 else [1]):
                    u,v = (3*i+offset)/(3*m), (3*j+offset)/(3*m)
                    weights = [1-u-v,u,v]
                    point = [_dot(weights,col) for col in zip(*(nodes[k] for k in vertices))]
                    shifted = [_dot(weights,col)*1e9 for col in zip(*moved)]
                    delta = _sub(shifted,frame["origin_nm"])
                    yield index,point,[_dot(axis,delta) for axis in basis],vector


def deposit(grid, path, sample, nodes, triangles, displacement, clearance, mode):
    visible,counts = visibility(path,nodes,triangles,displacement,clearance)
    signed = []
    for _,_,location,area in grid:
        values = sample(*location,visible=visible)
        flux = _cross(values[:3],[h.conjugate() for h in values[3:]])
        signed.append(_dot([z.real/2 for z in flux],area))
    return dict(id=mode["id"], wavelength_nm=mode["wavelength_nm"],
                signed_W=signed, total_W=fsum(signed), visibility=counts)


def combine(spec, grid, modes, bands, detector):
    points = [p for _,p,_,_ in grid]
    absorbed = []
    watts = [0.]*len(points)
    excluded = []
    for mode in modes:
        band = bands.get(mode["wavelength_nm"])
        for i,p in enumerate(mode["signed_W"]):
            if p < 0 or band is None:
                excluded.append(dict(id=mode["id"],sample=i,signed_W=p,missing_band=band is None))
                continue
            absorbed.append(p*band["absorptance"])
            watts[i] += absorbed[-1]*band["heat_fraction"]
    transfer = dict(frame="bench",source=spec["source"],points_m=points,
                    power_W=watts,total_W=fsum(watts))
    joint = None
    if not excluded and detector:
        loads = detector["power_W"]+watts
        joint = dict(frame="bench",source=detector["source"]+" + "+spec["source"],
                     points_m=detector["points_m"]+points,power_W=loads,total_W=fsum(loads))
    return dict(spec=spec,triangle_indices=[i for i,*_ in grid],modes=modes,excluded=excluded,
                covered_absorbed_W=fsum(absorbed),covered_heat=transfer,
                heat=None if excluded else transfer),joint
