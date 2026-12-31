"""Station-defined open elliptical fibers, axial and transverse checks."""
import json
import math
import sys

from . import hybrid_band
from .open_facet import np


def example():
    """Synthetic offset and twisted oval taper with circular leads."""
    return dict(source="synthetic two-bend fiber",frequencies_Hz=["194e12","193e12"],
                n_core=1.8,n_clad=1,scale_nm=[280,280],terms=5,
                stations=[[0,-40,-20,1100,1100,0],
                          [800,20,50,1150,1020,.5],
                          [1400,40,20,1100,1100,1.1]],
                slices=[1,1],subspaces=[[2,1,1,2],[2,1,1,2]],min_overlap=.9)


def solve(*, source, frequencies_Hz, n_core, n_clad, stations, slices, scale_nm, terms,
          subspaces, min_overlap, substrate_n=None, radiation_load=None, windows=()):
    """Return a hybrid_band report on doubled axial sampling with per-line changes."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if (not isinstance(stations,list) or len(stations)<2
            or any(not isinstance(row,list) or len(row)!=6 or
                   any(type(x) not in (int,float) or not math.isfinite(x) for x in row)
                   or min(row[3:5])<=0 for row in stations)
            or stations[0][0]!=0 or any(a[0]>=b[0] for a,b in zip(stations,stations[1:]))):
        raise ValueError("use rows [z_nm,x_nm,y_nm,diameter_x_nm,diameter_y_nm,angle_rad] increasing from z=0")
    if (not isinstance(slices,list) or len(slices)!=len(stations)-1
            or any(type(x) is not int or x<1 for x in slices)):
        raise ValueError("one positive slice count per station interval")
    if (substrate_n is None)!=(radiation_load is None):
        raise ValueError("supply substrate_n and radiation_load together")

    def guide(row):
        return dict(n_core=n_core,n_clad=n_clad,ellipse=True,center_nm=row[1:3],
                    core_nm=row[3:5],angle_rad=row[5])

    params = dict(left=guide(stations[0]),right=guide(stations[-1]),scale_nm=scale_nm,
                  terms=terms,polarization="both")
    if substrate_n is not None:
        params.update(right=dict(core_nm=[1,1],n_core=substrate_n,n_clad=substrate_n),
                      radiation_load=radiation_load)

    def run(factor):
        layers = []
        for a,b,count in zip(stations,stations[1:],slices):
            steps = count*factor
            for j in range(steps):
                t = (j+.5)/steps
                w = t*t*(3-2*t)
                section = guide([(1-w)*x+w*y for x,y in zip(a,b)])
                layers.append(dict(guide=section,length_nm=(b[0]-a[0])/steps))
        return hybrid_band.solve(parameters=dict(params,layers=layers),source=source,
                                 frequencies_Hz=frequencies_Hz,subspaces=subspaces,
                                 min_overlap=min_overlap,windows=windows,save_traces=True)

    coarse = run(1)
    refined = run(2)
    refined["fiber"] = dict(stations=stations,slices=slices,refinement_factor=2)
    for first,last in zip(coarse["samples"],refined["samples"]):
        info = last["axial"] = dict(coarse_status=first["status"],spectral_norm_S_change=None)
        if first["status"]=="solved" and last["status"]=="solved":
            # Identical native lead operators and frequency anchor at both resolutions.
            if first["aligned_H"]!=last["aligned_H"]:
                info["status"] = "changed_basis"
                continue
            delta = np.array(first["S"])-last["S"]
            info.update(status="compared",spectral_norm_S_change=float(
                np.linalg.norm(delta[:,:,0]+1j*delta[:,:,1],2)))
        else:
            info["status"] = "unavailable"
    return refined


if __name__=="__main__":
    if sys.argv[1:]==["--example"]:
        print(json.dumps(example(),allow_nan=False))
    elif not sys.argv[1:]:
        print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
    else:
        raise SystemExit("use --example or pass JSON on stdin")
