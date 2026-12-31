"""A registered layered study with separate optical, electronic and thermal clocks."""
import json
from pathlib import Path
import sys

from . import stack_store as store, workflow


def network(*, heat, links, fixed_K):
    """Pass only mapped power to the steady OS Physics network."""
    from os_physics import solve
    if heat["status"]!="computed":
        return dict(status="uncovered",gaps=heat["gaps"])
    powers = heat["power_W"]
    if any(p<0 for p in powers):
        return dict(status="unresolved",reason="negative_heat")
    result = solve(dict(kind="thermal",power_W=powers,links=links,fixed_K=fixed_K))
    return dict(status="computed",frame=heat["frame"],nodes_m=heat["nodes_m"],
                unmapped_W=heat["unmapped_W"],thermal=result)


def example():
    spec = store.example()
    spec["wavelengths_nm"] = [550,600]
    layers = [dict(epsilon_r=[3,.3],cells=3),dict(epsilon_r=[1.8,.2],cells=2),dict(epsilon_r=[2,.3])]
    spec["case"].update(support="absorbing",depths_cells=[3,8],layers=layers)
    planes = [dict(index=14,first=[0,0],shape=[3,3]),dict(index=15,first=[1,0],shape=[3,3])]
    mapping = dict(mixtures=[dict(p=dict(x=[1,0],y=[0,a])) for a in (1,-1)],planes=planes,tile_shape=[2,2])
    paths = [dict(plane=i,mixture="p",field="signal",amplitude=[[.5,0]]*2,
                  opl_nm=[550*i,450*i]) for i in (0,1)]
    contact = dict(paths=paths,direction=1,tau_s=3e-15,A_W=.48,dark_A=1e-13,
                   initial=dict(time_s=0,A=0))
    monitor = dict(contact,paths=[dict(paths[0],field="reference")],weight=-1)
    weights = [1e13,2e13]
    gates = dict(weights_Hz=weights,gates_s=[[1e-15,7e-15],[8e-15,21e-15]],
                 contacts=dict(pair=contact,monitor=monitor))
    thermal = dict(mixture="p",weights_Hz=weights,repetition_Hz=1e8,frame="bench",
                   nodes_m=[[0,0,2e-7],[0,0,3.75e-7],[0,0,5e-7],[0,0,1e-6]],
                   fractions={"voxel":[1,0,0,0],"layer.0":[0,1,0,0],"layer.1":[0,0,1,0],
                              "depth.0":[0,0,1,0],"depth.1":[0,0,.5,.5],"tail":[0,0,0,1]})
    return dict(spec=spec,mapping=mapping,analysis=dict(steps=[
        dict(id="readout",call="stack_store.detect",receiver="camera",arguments=gates),
        dict(id="loss",call="stack_store.heat",receiver="camera",arguments=thermal),
        dict(id="support",call="stack_experiment.network",arguments=dict(
            heat={"$result":["loss"]},links=[[0,1,1e-9],[1,2,2e-9],[2,3,3e-9]],fixed_K={"3":300}))]))


def loaded_example():
    """Two dispersive reflective leads feeding registered absorption and detector gates."""
    job = example()
    job["mapping"].pop("mixtures")
    def network(w):
        lead = dict(length_nm=100,beta_nm_inv=[2*3.141592653589793*1.45/w,.001])
        return dict(names=["x","y"],wavelength_nm=w,drive_sqrt_J_Hz=[[1e-18,0],[0,3e-19]],
                    segments=[lead,lead],reflection=[[[0,0],[.6,0]],[[.6,0],[0,0]]],
                    transmission=[[[.8,0],[0,0]],[[0,0],[.8,0]]])
    job["mapping"]["networks"] = [network(w) for w in job["spec"]["wavelengths_nm"]]
    readout,heat,_ = job["analysis"]["steps"]
    contacts = readout["arguments"]["contacts"]
    for contact in contacts.values():
        for path in contact["paths"]:
            path["mixture"] = "loaded"
    contacts["lead"] = dict(direction=1,tau_s=0,A_W=.48,dark_A=0,weight=0,
                            analyzer=[[[.6,0],[0,.8]]]*2)
    heat["arguments"]["mixture"] = "loaded"
    heat["arguments"]["fractions"].update({"lead.0":[0,1,0,0],"lead.1":[0,0,1,0]})
    return job


def run(directory, **request):
    return bound(directory, {}, **request)


def bound(directory, templates, *, spec, mapping, analysis, workers=1):
    """Produce a new trusted archive and evaluate its read-only workflow."""
    root = Path(directory)
    root.mkdir(mode=0o700)
    bank, camera = root/"bank",root/"camera"
    with (root/"request.json").open("x",encoding="utf8") as handle:
        json.dump(dict(spec=spec,mapping=mapping,analysis=analysis,workers=workers),handle,allow_nan=False)
    solved = store.write(bank,workers=workers,**spec)
    store.register(bank,destination=camera,**mapping)
    rendered = store.render(bank,destination=camera,workers=workers)
    result = workflow.bound(dict(templates,camera=camera),**analysis)
    store._put(root/"analysis",dict(request_sha256=_key(root),analysis=result,
                                   runtime=store._runtime()),None)
    return dict(solved=solved,rendered=rendered,analysis=result)


def _key(root):
    from hashlib import sha256
    return sha256((root/"request.json").read_bytes()).hexdigest()


def replay(directory, templates=None):
    """Verify the saved request, recompute all fields and compare analysis outputs."""
    from .stack_reader import _load
    root = Path(directory)
    saved,_ = _load(root/"analysis")
    if saved["request_sha256"]!=_key(root):
        raise ValueError("changed experiment request")
    request = json.loads((root/"request.json").read_bytes())
    camera = root/"camera"
    lines = store.replay(root/"bank",destination=camera,workers=request["workers"])
    report = dict(lines=lines,same_environment=saved["runtime"]==store._runtime(),
                  matches=False,analysis="skipped")
    if all(row["matches"] for row in lines):
        value = workflow.bound(dict(templates or {},camera=camera),**request["analysis"])
        delta = store._difference(saved["analysis"],value)
        report.update(matches=not delta,analysis=delta or "identical")
    return report


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",nargs="?")
    parser.add_argument("--templates",type=json.loads,default={})
    actions = parser.add_mutually_exclusive_group()
    for name in ("example","loaded","replay"):
        actions.add_argument("--"+name,action="store_true")
    args = parser.parse_args()
    if args.example or args.loaded:
        result = loaded_example() if args.loaded else example()
    elif not args.directory:
        parser.error("provide experiment directory")
    elif args.replay:
        result = replay(args.directory,args.templates)
    else:
        result = bound(args.directory,args.templates,**json.load(sys.stdin))
    json.dump(result,sys.stdout,allow_nan=False)
    if args.replay and not result["matches"]:
        sys.exit(1)
