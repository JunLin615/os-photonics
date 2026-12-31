"""Finite patterned coatings in front of a planar support, bench +z outward."""
from math import isfinite


def expand(case,line_laws,*,pitch_nm,origin_xy_nm,bottom_nm,counts,line_indices):
    """Build disjoint dipoles with exact local base heights and integer layers."""
    nx,ny = len(bottom_nm[0]),len(bottom_nm)
    x0,y0 = origin_xy_nm
    if (not nx or not counts or not 0<pitch_nm<float("inf") or not all(map(isfinite,(x0,y0)))
            or len(line_indices)!=len(case) or len(line_laws)!=len(case)
            or any(len(face)!=ny or any(len(row)!=nx for row in face)
                   for face in [bottom_nm,*counts])):
        raise ValueError("require matching rectangular membrane and spectral arrays")
    sites = []
    for y,row in enumerate(bottom_nm):
        for x,z in enumerate(row):
            if not isfinite(z) or z<0:
                raise ValueError("require nonnegative base height above support")
            for j,layer in enumerate(counts):
                n = layer[y][x]
                if type(n)!=int or n<0:
                    raise ValueError("supply nonnegative integer thickness in cubes")
                for i in range(n):
                    center = [x0+x*pitch_nm,y0+y*pitch_nm,z+(i+.5)*pitch_nm]
                    sites.append(dict(layer=j,xy=[x,y],center_nm=center))
                z += n*pitch_nm
    if not sites:
        raise ValueError("empty membrane")
    cases,profiles = [],[]
    for c,laws,indices in zip(case,line_laws,line_indices):
        split = len(c["support_layers"])
        if (len(indices)!=len(counts) or len(laws)!=split+len(counts)
                or "cells" in c or "pitch_nm" in c):
            raise ValueError("use one index and thermal law per membrane layer, no extra cells")
        cells = [dict(n=indices[s["layer"]],center_nm=s["center_nm"]) for s in sites]
        profiles.append(laws[:split]+[laws[split+s["layer"]] for s in sites])
        cases.append(dict(c,cells=cells,pitch_nm=pitch_nm))
    return cases,profiles,sites


def support(case,line_laws,*,pitch_nm,origin_nm,material_ids,line_indices):
    """Append a finite 3-D support to the joint dipole system above z=0."""
    x0,y0,z0 = origin_nm
    if (not 0<pitch_nm<float("inf") or not all(map(isfinite,origin_nm))
            or z0<pitch_nm/2 or not material_ids or not material_ids[0]
            or not material_ids[0][0] or not case or len(line_indices)!=len(case)
            or len(line_laws)!=len(case) or not line_indices[0]):
        raise ValueError("supply support centres in front, a 3-D mask and line indices")
    ny,nx = len(material_ids[0]),len(material_ids[0][0])
    count = len(line_indices[0])
    sites = []
    for k,plane in enumerate(material_ids):
        if len(plane)!=ny or any(len(row)!=nx for row in plane):
            raise ValueError("non-rectangular support mask")
        for j,row in enumerate(plane):
            for i,m in enumerate(row):
                if type(m)!=int or not -1<=m<count:
                    raise ValueError("support index outside material list")
                if m>=0:
                    center = [x0+i*pitch_nm,y0+j*pitch_nm,z0+k*pitch_nm]
                    sites.append(dict(material=m,ijk=[i,j,k],center_nm=center))
    if not sites:
        raise ValueError("empty support")
    cases,profiles = [],[]
    for c,laws,indices in zip(case,line_laws,line_indices):
        cells = c.get("cells",[])
        split = len(c["support_layers"])+len(cells)
        if (len(indices)!=count or len(laws)!=split+count
                or c.get("pitch_nm",pitch_nm)!=pitch_nm):
            raise ValueError("use a common pitch and append one law per support material")
        extra = [dict(n=indices[s["material"]],center_nm=s["center_nm"]) for s in sites]
        cases.append(dict(c,pitch_nm=pitch_nm,cells=cells+extra))
        profiles.append(laws[:split]+[laws[split+s["material"]] for s in sites])
    return cases,profiles,sites
