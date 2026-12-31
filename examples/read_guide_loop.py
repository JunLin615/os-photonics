"""Export one trusted steady state, using only standard Python."""
import argparse
import hashlib
import json
import math
from zipfile import ZipFile


def audit(run,settings):
    """Recompute the last residual and heat accounting from archived arrays."""
    last = run["history"][-1]
    state = run["returned"]
    mapping = run["mapping"]
    grid = mapping["grid"]
    temperature = run["thermal"]["temperature_K"]
    cells = math.prod(grid["shape"])
    if (len(temperature)!=cells or len(grid["generation_W_m3"])!=cells
            or len(mapping["covered_heat_W"])!=cells or mapping["status"]!="mapped"):
        raise ValueError("incomplete mapped thermal grid")
    sections = mapping["sections"]
    changes = []
    for prefix,weights,means in (("","core_weights","mean_K"),("clad_","clad_weights","clad_mean_K")):
        if prefix and means not in state:
            continue
        old,new = last["input_"+prefix+"K"],last["returned_"+prefix+"K"]
        if len(old)!=len(sections) or len(new)!=len(old) or new!=state[means]:
            raise ValueError("inconsistent section history")
        for a,b,s in zip(old,new,sections):
            if a is None and b is None and prefix:
                continue
            mean = math.fsum(temperature[i]*weight for i,weight in s[weights])
            if mean!=b:
                raise ValueError("inconsistent returned mean")
            changes.append(abs(a-mean))
    if "lead_materials" in settings:
        for side,law in settings["lead_materials"].items():
            section = mapping["leads"][side]
            for region in (["core","clad"] if "clad" in law else ["core"]):
                mean = math.fsum(temperature[i]*w for i,w in section[region+"_weights"])
                if mean!=last["returned_lead_K"][side][region] or mean!=state["lead_K"][side][region]:
                    raise ValueError("inconsistent lead temperature")
                changes.append(abs(mean-last["input_lead_K"][side][region]))
    if settings.get("transverse"):
        columns = [[math.fsum(temperature[i]*w for i,w in weights)
                    for weights in s["column_weights"]] for s in sections]
        previous_columns = last["input_column_K"]
        if (len(previous_columns)!=len(columns) or
                any(len(a)!=len(b) for a,b in zip(previous_columns,columns))):
            raise ValueError("inconsistent transverse history")
        changes.extend(abs(x-y) for a,b in zip(previous_columns,columns) for x,y in zip(a,b))
        if columns!=state["column_K"]:
            raise ValueError("inconsistent transverse temperatures")
    if settings.get("lead_transverse"):
        for side,section in mapping["leads"].items():
            old = last["input_lead_column_K"][side]
            new = [math.fsum(temperature[i]*w for i,w in weights) for weights in section["column_weights"]]
            if new!=state["lead_column_K"][side] or len(old)!=len(new):
                raise ValueError("inconsistent lead columns")
            changes.extend(abs(x-y) for x,y in zip(old,new))
    if "mechanics" in settings or settings.get("transverse") or settings.get("lead_transverse"):
        previous = state.get("previous_grid_K")
        if previous is None or len(previous)!=cells:
            raise ValueError("need save_previous_grid for grid audit")
        delta = max(abs(a-b) for a,b in zip(previous,temperature))
        if delta!=last["grid_delta_K"]:
            raise ValueError("inconsistent thermal grid change")
        changes.append(delta)
    if settings.get("follow_solid_m") is not None:
        moved = state["mechanical"]["deformed_m"]
        sampled = state["sample_nodes_m"]
        if len(sampled)!=len(moved) or any(len(p)!=3 for p in sampled+moved):
            raise ValueError("incomplete moving thermal samples")
        distance = max(abs(a-b) for x,y in zip(moved,sampled) for a,b in zip(x,y))
        if distance!=last["node_delta_m"] or not distance<=settings["follow_solid_m"]:
            raise ValueError("moving thermal residual mismatch")
        if any(grid[k]!=v for k,v in run["history"][-2]["next_target"].items()):
            raise ValueError("inconsistent moving thermal layout")
    if settings.get("mechanics",{}).get("relief_snap_nm") is not None:
        names = ["entrance_nm","exit_nm"]
        if len(settings["materials"])>1:
            names.append("joints_nm")
        if settings["mechanics"].get("relief_sweep"):
            names.append("swept_faces_nm")
        if not last["faces_settled"] or any(run["report"]["relief"][k]!=state["report"]["relief"][k]
                                            for k in names):
            raise ValueError("moving relief mismatch")
    residual = max(changes)
    if residual!=last["residual_K"] or not residual<=settings["tolerance_K"]:
        raise ValueError("steady residual mismatch")
    heat = math.fsum(mapping["covered_heat_W"])
    bath = math.fsum(run["thermal"]["environment_W"])
    if "joints_nm" in state["report"].get("relief",{}):
        sections = mapping["slabs"]
    sections = sections+list(mapping.get("leads",{}).values())
    outside = math.fsum(s["outside_W"] for s in sections)
    if (heat,bath,outside)!=(last["heat_W"],last["environment_W"],last["outside_W"]):
        raise ValueError("inconsistent power history")
    volume = math.prod(grid["spacing_m"])
    generated = [v*volume for v in grid["generation_W_m3"]]
    fraction = settings["heat_fraction"]
    return dict(residual_K=residual,tolerance_K=settings["tolerance_K"],mapped_W=heat,
                max_cell_difference_W=max(abs(a-b) for a,b in zip(generated,mapping["covered_heat_W"])),
                generation_minus_bath_W=math.fsum(generated)-bath,outside_absorbed_W=outside,
                excluded_heat_W=outside*fraction,transfer_difference_W=heat-math.fsum(s["heat_W"] for s in sections),
                quadrature_difference_W=math.fsum(s["quadrature_delta_W"] for s in sections))


def read(filename,name,*,verify=False):
    with ZipFile(filename) as archive:
        manifest = json.loads(archive.read("manifest.json"))
        if manifest["schema"] not in ("os-photonics/archive/1","os-photonics/archive/2"):
            raise ValueError("unknown archive")
        matches = [(i,e) for i,e in enumerate(manifest["entries"],1) if e.get("id")==name]
        if len(matches)!=1:
            raise ValueError("expected one steady guide record")
        i,entry = matches[0]
        payload = archive.read(f"{i}.json")
        if hashlib.sha256(payload).hexdigest()!=entry["sha256"]:
            raise ValueError("guide digest mismatch")
        record = json.loads(payload)
    if record["input"]["utility"]!="hybrid_loop":
        raise ValueError("expected a guide loop")
    run = record["result"]
    if run["status"]!="converged":
        raise ValueError("cannot export steady data: "+run["status"])
    state = run["returned"]
    if verify:
        return audit(run,record["input"]["arguments"]["settings"])
    return dict(source=manifest["source"],physics_source=run["physics_source"],
                residual=run["history"][-1],thermal_grid=run["mapping"]["grid"],
                temperature_K=run["thermal"]["temperature_K"],solid=state.get("solid"),
                mechanical=state.get("mechanical"),report=state["report"],drive=run["output_drive"],
                power=run["output_power"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file")
    parser.add_argument("name")
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--audit",action="store_true")
    options.add_argument("--field",choices=["report","drive","power","mechanical","temperature_K"])
    args = parser.parse_args()
    result = read(args.file,args.name,verify=args.audit)
    print(json.dumps(result if args.field is None else result[args.field],allow_nan=False))
