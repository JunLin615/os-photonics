"""Fit common wedge coherence and qualify registered two-face deposition sites."""
import json
from math import cos, isfinite, radians, tan
import sys

from .deposition import import_batch
from .wedge_system import np, solve as study, _runs


def _mask(nodes, runs):
    mask = np.zeros(len(nodes)-1,dtype=bool)
    for a,b in runs:
        mask |= (nodes[:-1]>=a)&(nodes[1:]<=b)
    return mask


def solve(*, spec, constants_csv, thickness_csv, coherence_range, observations, channels, panels=128, profile=None, rear_map=None, front_map=None):
    """Apply fit restrictions only. Evaluate holdout and system separately."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    batch = import_batch(spec,constants_csv.encode("utf8"),thickness_csv.encode("utf8"))
    points = batch["scenarios"][0]["points"]
    local = {p["id"]:[] for p in points}
    splits = {c["id"]:"system" for c in channels}
    if not channels or len(splits)!=len(channels):
        raise ValueError("provide unique system channels")
    for obs in observations:
        c = dict(obs)
        key,site,split = c["id"],c.pop("site"),c.pop("split")
        value,tol = c.pop("reading_W"),c.pop("atol_W")
        if (site not in local or key in splits or split not in ("fit","holdout")
                or not isfinite(value) or not isfinite(tol) or tol<0
                or set(c)-{"id","port","bin_nm","response","weights"}):
            raise ValueError("expected unique observation, known site, split and finite reading interval")
        local[site].append(dict(c,min_W=value-tol,max_W=value+tol))
        splits[key] = split
    if not 0<=coherence_range[0]<coherence_range[1]<=1 or type(panels)!=int or not 1<=panels<=4096:
        raise ValueError("expected coherence interval and 1..4096 panels")
    nodes = np.linspace(*coherence_range,num=panels+1)
    groups = {s:(np.ones(panels,dtype=bool),np.zeros(panels,dtype=bool)) for s in set(splits.values())}
    settings = spec["conditions"]
    front = len(batch["layers"])
    layers = batch["layers"]+batch.get("back_layers",[])
    sites = {}
    if {"profile","rear_screen","front_screen"} & settings.keys():
        raise ValueError("provide registered deposition CSV separately from site conditions")

    def support(name, spec_map):
        extra = import_batch(spec,constants_csv.encode("utf8"),spec_map["thickness_csv"].encode("utf8"))
        batch["provenance"][name+"_sha256"] = extra["provenance"]["thickness_sha256"]
        tracks = {}
        for sample in points+extra["scenarios"][0]["points"]:
            line = tracks.setdefault(sample["y_mm"],{})
            if sample["x_mm"] in line:
                raise ValueError("duplicate deposition coordinates")
            line[sample["x_mm"]] = [l["thickness_nm"]+d for l,d in zip(layers,sample["delta_nm"])]
        return tracks

    maps = {}
    if profile is not None:
        if set(profile)!={"thickness_csv","beamlets","width_ratio"}:
            raise ValueError("provide extra thickness sites, beamlets and width ratio")
        profiles = support("profile",profile)
    for face, spec_map, indices, scale in [
            ("front",front_map,slice(None,front),1.),
            ("rear",rear_map,slice(front,None),cos(radians(settings["wedge_deg"])))]:
        if spec_map is None:
            continue
        if (profile is not None or not layers[indices]
                or set(spec_map)!={"edges_nm","thickness_csv","q_range"}):
            raise ValueError(f"give a {face} map for deposited layers without profile")
        edges = np.asarray(spec_map["edges_nm"],float)
        if edges.ndim!=1 or len(edges)<2 or not np.all(np.isfinite(edges)) or not np.all(np.diff(edges)>0):
            raise ValueError("give increasing tangent edges")
        centers = .5*(edges[1:]+edges[:-1])*scale
        maps[face] = (support(face+"_map",spec_map),indices,centers,edges,spec_map["q_range"])
    for point in points:
        name = point["id"]
        depths = [l["thickness_nm"]+d for l,d in zip(layers,point["delta_nm"])]
        stack = [dict(l,thickness_nm=d) for l,d in zip(layers,depths)]
        depth = settings["substrate_thickness_nm"]+1e6*point["x_mm"]*tan(radians(settings["wedge_deg"]))
        plate = dict(settings,source=spec["source"],layers=stack[:front],
                     back_layers=stack[front:],substrate_thickness_nm=depth)
        if profile is not None:
            line = profiles[point["y_mm"]]
            plate["profile"] = dict(source=spec["source"],beamlets=profile["beamlets"],
                width_ratio=profile["width_ratio"],x_nm=[(x-point["x_mm"])*1e6 for x in sorted(line)],
                thickness_nm=[line[x] for x in sorted(line)])
        for face,(tracks,indices,centers,edges,span) in maps.items():
            line = tracks[point["y_mm"]]
            x = np.array([(value-point["x_mm"])*1e6 for value in sorted(line)])
            if centers[0]<x[0] or centers[-1]>x[-1]:
                raise ValueError(f"deposition must cover every {face} strip center")
            values = np.array([line[value][indices] for value in sorted(line)])
            strips = np.column_stack([np.interp(centers,x,col) for col in values.T])
            plate[face+"_screen"] = dict(source=spec["source"],edges_nm=edges.tolist(),
                                        thickness_nm=strips.tolist(),q_range=span)
        data = study(plate=plate,coherence_range=coherence_range,panels=panels,
                     channels=channels+local[name])
        for key,result in data["channels"].items():
            good,bad = groups[splits[key]]
            good &= _mask(nodes,result.get("pass_panels",[]))
            bad |= _mask(nodes,result.get("fail_panels",[]))
        sites[name] = dict(x_mm=point["x_mm"],y_mm=point["y_mm"],thickness_nm=depths,
                           substrate_thickness_nm=depth,channels=data["channels"],
                           media_by_beam=data["media_by_beam"])
    fit,excluded = groups.get("fit",(np.ones(panels,dtype=bool),np.zeros(panels,dtype=bool)))
    def assess(split):
        if split not in groups:
            return dict(status="absent")
        good,bad = groups[split]
        status = ("inconsistent_fit" if excluded.all() else
                  "fail" if (fit&bad).any() else
                  "pass" if fit.any() and (excluded|good).all() else "unresolved")
        return dict(status=status,pass_on_fit=_runs(nodes,fit&good),
                    fail_on_fit=_runs(nodes,fit&bad),
                    unchecked=_runs(nodes,~excluded&~(good|bad)))
    return dict(provenance=batch["provenance"],coherence_range=coherence_range,panels=panels,
                sites=sites,splits=splits,fit=_runs(nodes,fit),excluded=_runs(nodes,excluded),
                undecided=_runs(nodes,~(fit|excluded)),holdout=assess("holdout"),system=assess("system"))


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
