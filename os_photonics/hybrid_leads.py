"""Constrained, independently mounted finite leads on a fixed optical device."""
import math
from copy import deepcopy

from .hybrid_facet import np


def constrained(request, cold, grid, temperatures, mounts):
    """Fit mean face motion and a photoelastic tensor per mounted lead."""
    from .hybrid_solid import _thermal_solid, _project
    from .hybrid_band import solve

    params = request["parameters"]
    leads = request["exterior_leads"]
    if (not isinstance(mounts,dict) or set(mounts)!=set(leads) or params["polarization"]!="both"
            or not request["save_traces"] or not request["retain"] or not request["subspaces"]):
        raise ValueError("use both sectors, save_traces, retain, subspaces and a mount per finite lead")
    planes = list(request["exterior_planes_nm"])
    end = sum(layer["length_nm"] for layer in params["layers"])
    evidence = {}
    for side,mount in mounts.items():
        if (not isinstance(mount,dict) or set(mount)-{"zero_shear_below","clip"}!=
                {"solid","stress_free_K","groups","laws","tolerance_m","strain_kind","follow_port"}
                or type(mount["follow_port"]) is not bool):
            raise ValueError("supply a single-section solid projection and boolean follow_port")
        options = dict(mount)
        follow = options.pop("follow_port")
        solid = options.pop("solid")
        stress_free = options.pop("stress_free_K")
        tol = options["tolerance_m"]
        body,result,nodal,_ = _thermal_solid(grid,temperatures,solid,stress_free,None,tol)
        i = int(side=="right")
        origin,length = (end,planes[1]-end) if i else (planes[0],-planes[0])
        lead = leads[side]
        layer = dict(lead,length_nm=length)
        guide = dict(layer["guide"])
        if "photoelastic" in lead or "epsilon_lossless" in guide:
            raise ValueError("supply unstrained leads")
        if follow and (cold["tables"][0]["exterior_leads"][side].get(
                "guide",params[side])!=params[side]):
            raise ValueError("following port must be the same cold guide as its lead")
        fit = _project(band=dict(parameters=dict(layers=[layer])),solid=body,result=result,
                       origin_m=origin*1e-9,flat_faces=False,**options)
        section = fit["sections"][0]
        face = np.asarray(section["face_m"])*1e9
        if abs(face[2,1-i])>tol*1e9:
            raise ValueError("lead mean displacement must vanish axially at the device")
        planes[i] += float(face[2,i])
        guide["core_nm"] = (np.asarray(guide["core_nm"])+face[:2,1]-face[:2,0]).tolist()
        theta = guide.get("angle_rad",0)
        c,s = math.cos(theta),math.sin(theta)
        delta = np.array([[c,-s],[s,c]]) @ face[:2].mean(axis=1)
        guide["center_nm"] = (np.asarray(guide.get("center_nm",[0,0]))+delta).tolist()
        lead.update(guide=guide,photoelastic=section["photoelastic"])
        if "column_strain" in section:
            lead["photoelastic"] = dict(core_laws=[
                dict(section["photoelastic"],strain=e) for e in section["column_strain"]])
        if follow:
            # Matched geometry and thermo-optic index, lossless isotropic exterior.
            params[side] = dict(guide)
        evidence[side] = dict(solid=body,mechanical=result,nodal_K=nodal.tolist(),
                              projection=fit,follow_port=follow)
    request["exterior_planes_nm"] = planes
    return dict(report=solve(**request,_cold=cold),lead_solids=evidence)


def example():
    """Synthetic two-gap measurement with laterally restrained optical leads."""
    from .utilities import guide
    case = guide("hybrid_loop")["example"]
    case["physics_source"] = "OS Physics 4862671c18c468db0846ba8eb2bf9dbadef81f23"
    band,settings,drive = [case[k] for k in ("band","settings","receiver")]
    band.update(source="synthetic open spacers with mounted leads",frequencies_Hz=["194e12"],
                save_traces=True,retain=[2,2],subspaces=[[2],[2]],exterior_planes_nm=[-250,950],
                exterior_leads={s:dict(k_core=.02,shape=[2,1,2]) for s in ("left","right")})
    layers = band["parameters"]["layers"]
    for index,d in [(0,80),(2,120)]:
        layers.insert(index,dict(length_nm=d,continuous_orders=[24,32],shape=[1,1,1],
                                 guide=dict(core_nm=[250,250],n_core=1,n_clad=1)))
    drive.update(lines=drive["lines"][:1],reference_planes_nm=[-250,-250,950,950])
    mount = settings.pop("mechanics")
    law = settings["materials"][0]
    settings.update(lead_mechanics={},lead_materials={},materials=[dict(law,dk_dK=0),law,dict(law,dk_dK=0)])
    settings["target"].update(origin_m=[-150e-9,-150e-9,-300e-9],shape=[1,1,13],
                              spacing_m=[300e-9,300e-9,100e-9])
    for side,z in [("left",-250),("right",700)]:
        spec = deepcopy(mount)
        spec.update(follow_port=True,zero_shear_below=1e-16)
        solid = spec["solid"]
        for j,node in enumerate(solid["nodes_m"]):
            node[2] = (z+250*(j//4))*1e-9
        solid["fixed"] = [d for d in range(24) if d%3!=2 or (d<12)==(side=="right")]
        settings["lead_mechanics"][side] = spec
        settings["lead_materials"][side] = dict(law)
    return case
