"""Open rectangular S-bends via midpoint sections along a cubic centre line."""
import json
import math
import sys

from .hybrid_facet import solve as facet, np, _positive


def sections(*, guide, offset_nm, length_nm, slices, scale_nm, terms, material=None):
    """Return hybrid_facet parameters reusable with hybrid_band."""
    if (not isinstance(offset_nm,list) or len(offset_nm)!=2
            or not all(type(v) in (float,int) and math.isfinite(v) for v in offset_nm)
            or not _positive(length_nm) or type(slices) is not int or slices < 1
            or not isinstance(guide,dict) or "center_nm" in guide):
        raise ValueError("supply centered guide, [dx,dy], positive projected length and slice count")
    if material is None:
        material = {}
    if not isinstance(material,dict) or set(material)-{"k_core","k_clad","shape","nodes","padding"}:
        raise ValueError("use internal layer loss and sampling options only")

    def at(t):
        return dict(guide,center_nm=[(t*t*(3-2*t)-.5)*d for d in offset_nm])

    layers = [dict(material,guide=at((j+.5)/slices),length_nm=length_nm/slices) for j in range(slices)]
    return dict(left=at(0),right=at(1),layers=layers,scale_nm=scale_nm,terms=terms,polarization="both")


def solve(*, wavelength_nm, slices, **geometry):
    """Separate axial partition changes from transverse projection changes."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    runs = []
    for count in (slices,2*slices):
        parameters = sections(**geometry,slices=count)
        runs.append(facet(wavelength_nm=wavelength_nm,**parameters))
    low, high = runs
    result = dict(coarse=low,refined=high,refined_parameters=parameters,
                  status=high["status"],max_S_change=None)
    if high["fine"]["S"] is not None:
        a,b = (np.array(run["fine"]["S"]) for run in runs)
        result["max_S_change"] = float(np.linalg.norm(a-b,axis=-1).max())
    return result


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
