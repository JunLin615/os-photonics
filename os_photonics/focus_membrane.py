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
