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


def _bands(*, source, frequencies_Hz, n_core, n_clad, stations, slices, scale_nm, terms,
          subspaces, min_overlap, substrate_n=None, radiation_load=None, windows=(),
          entrance_n=None, left_load=None, retain=None):
    """Prepare coarse and refined requests using identical open ends."""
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
    if (entrance_n is None)!=(left_load is None) or (entrance_n is not None and substrate_n is not None):
        raise ValueError("use entrance_n with left_load and retain at least one guided end")
    if entrance_n is not None:
        params.update(left=dict(core_nm=[1,1],n_core=entrance_n,n_clad=entrance_n),
                      left_load=left_load)
    if substrate_n is not None:
        params.update(right=dict(core_nm=[1,1],n_core=substrate_n,n_clad=substrate_n),
                      radiation_load=radiation_load)

    def prepare(factor):
        layers = []
        for a,b,count in zip(stations,stations[1:],slices):
            steps = count*factor
            for j in range(steps):
                t = (j+.5)/steps
                w = t*t*(3-2*t)
                section = guide([(1-w)*x+w*y for x,y in zip(a,b)])
                layers.append(dict(guide=section,length_nm=(b[0]-a[0])/steps))
        return dict(parameters=dict(params,layers=layers),source=source,**({"retain":retain} if retain is not None else {}),
                                 frequencies_Hz=frequencies_Hz,subspaces=subspaces,
                                 min_overlap=min_overlap,windows=windows,save_traces=True)

    return prepare(1),prepare(2)


def band(**fiber):
    """Return the requested station discretization for arbitrary band composition."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    return _bands(**fiber)[0]


def thermal_band(*, fiber, divisions, rings, depth_cells, k_core, nodes=6):
    """Turn the requested station slices into fitted core and host columns.

    Feed the returned band to hybrid_loop.solve with transverse and finite_clad.
    The infinite exterior uses the lossless cladding of the station model.
    """
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    if (any(type(v) is not int or v<1 for v in (divisions,rings,depth_cells,nodes))
            or divisions<2 or nodes>64 or type(k_core) not in (int,float)
            or not 0<=k_core<math.inf):
        raise ValueError("use >=2 core divisions, positive ring/depth counts, 1..64 nodes and passive k_core")
    band,_ = _bands(**fiber)
    band["windows"] = list(band["windows"])
    # Map every concentric square to a circle. The shared boundary is a
    # polygon, so all finite columns belong to exactly one of the materials.
    t = (np.arange(-rings,divisions+rings+1)-divisions/2)*2/divisions
    x,y = np.meshgrid(t,t)
    radial = np.hypot(x,y)
    factor = np.maximum(abs(x),abs(y))/np.where(radial==0,1,radial)
    unit = np.stack((x*factor,y*factor),axis=-1)
    for layer in band["parameters"]["layers"]:
        guide = layer["guide"]
        del guide["ellipse"]  # finite layers now use explicit fitted polygons
        angle = guide["angle_rad"]
        c,s = math.cos(angle),math.sin(angle)
        vertices = (unit*guide["core_nm"]/2) @ [[c,s],[-s,c]]+guide["center_nm"]
        layer.update(vertices_nm=vertices.tolist(),shape=[divisions,divisions,depth_cells],
                     padding=[rings,rings],nodes=nodes,k_core=k_core)
    return band


def thermal_example():
    """Synthetic fifth channel in a clamped, twisted, two-section fiber."""
    from .utilities import guide
    case = guide("hybrid_loop")["example"]
    fiber = dict(example(),frequencies_Hz=["194e12"])
    band = thermal_band(fiber=fiber,divisions=2,rings=1,depth_cells=1,k_core=.002,nodes=14)
    case.update(band=band,physics_source="synthetic, tested with OS Physics 1ab9073256f35e81b9f083cf2d986b8501aeca91")
    case["receiver"].update(channels=[s+str(j) for s in ("left","right") for j in range(6)],
                            reference_planes_nm=[0]*6+[1400]*6,
                            lines=[dict(frequency_Hz="194e12",incident=[[0,0]]*4+[[.003,0]]+[[0,0]]*7)])
    settings = case["settings"]
    law = settings["materials"][0]
    settings.update(transverse=True,finite_clad=[[1.08,.001] for _ in range(2)],
                    section_k_W_mK=[[2,4],[3,5]],
                    materials=[dict(law,clad=dict(law,dn_dK=-.0001,dk_dK=0.)) for _ in range(2)])
    settings["target"].update(origin_m=[-1.3e-6,-1.3e-6,0],spacing_m=[6.5e-7,6.5e-7,4e-7],shape=[4,4,4])
    mech = settings["mechanics"]
    solid = mech["solid"]
    solid["nodes_m"] = (np.array(solid["nodes_m"])*[10,10,2.8]).tolist()
    solid["fixed"] = list(range(12))
    settings["mechanics"] = dict(solid=solid,stress_free_K=300,tolerance_m=1e-18,fitted=True,
                                  laws=[dict(core=mech["laws"][0],clad=mech["laws"][0]) for _ in range(2)])
    return case


def solve(*, source, frequencies_Hz, n_core, n_clad, stations, slices, scale_nm, terms,
          subspaces, min_overlap, substrate_n=None, radiation_load=None, windows=(),
          entrance_n=None, left_load=None, retain=None):
    """Return a hybrid_band report on doubled axial sampling with per-line changes."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    first_pass,second_pass = _bands(**locals())
    coarse = hybrid_band.solve(**first_pass)
    refined = hybrid_band.solve(**second_pass)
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
    elif sys.argv[1:]==["--thermal-example"]:
        print(json.dumps(thermal_example(),allow_nan=False))
    elif not sys.argv[1:]:
        print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
    else:
        raise SystemExit("use --example, --thermal-example or pass JSON on stdin")
