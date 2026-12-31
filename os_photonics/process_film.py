"""Convert isotropic film stacks to registered offline channels and layer loads."""
from cmath import exp
from math import fsum, pi, sqrt

from . import solve as kernel
from . import process_table as pt


def solve(*, device, source, stack, samples, distance_nm=(0,0)):
    """Sample both ports from front incidence coordinates, optionally drive each mode."""
    if (not samples or len(distance_nm)!=2 or set(stack)-{"incident_n","substrate_n","layers"}
            or any(set(layer)-{"n","thickness_nm"} for layer in stack.get("layers",[]))):
        raise ValueError("give bare film parameters, two plane distances and front samples")
    jobs = []
    for sample in samples:
        if set(sample)-{"launch"}!={"wavelength_nm","angle_deg"}:
            raise ValueError("give wavelength_nm, front angle_deg and optional launch")
        ray = dict(stack,wavelength_nm=sample["wavelength_nm"],angle_deg=sample["angle_deg"])
        jobs.extend([dict(ray,task="film",polarization="s"),
                     *(dict(ray,task="filmports",polarization=p) for p in "sp")])
    results = iter(kernel(jobs))
    converters = [dict(id=f"{device}.{side}.{q}",device=device,source=source,
                       quantity=q,side=side,kind="simulated",planes="film faces",samples=[])
                  for side in ("front","rear") for q in "RT"]
    drivers = []
    for sample in samples:
        film,s,p = (next(results)["result"] for _ in range(3))
        indices = film["indices"][0],film["indices"][-1]
        h = s["kx_over_k0"]
        for k,channel in enumerate(converters):
            i = k//2
            j = i if channel["quantity"]=="R" else 1-i
            # In p = k cross s the tangential component reverses on reflection.
            pp = [(-v if i==j else v) for v in p["S"][j][i]]
            ref = dict(n=indices[i][0],tangent_n=h,distance_nm=distance_nm[i])
            angle = s["rear_angle_deg"] if i else sample["angle_deg"]
            channel["samples"].append(dict(wavelength_nm=sample["wavelength_nm"],angle_deg=angle,
                reference=ref,matrix=[[s["S"][j][i],[0,0]],[[0,0],pp]]))
        if "launch" in sample:
            if not {"jones","power_W"}<=set(sample["launch"])<={
                    "jones","power_W","counter_jones","coherence"}:
                raise ValueError("give a Jones launch from the front plane")
            ray = dict(wavelength_nm=sample["wavelength_nm"],angle_deg=sample["angle_deg"],
                       polarization="jones")
            path = dict(sample["launch"],steps=[dict(channel=converters[0]["id"],ray=ray)],absorb=True)
            drivers.append(dict(id=str(len(converters[0]["samples"])-1),
                                limits_W=[0,path["power_W"]],paths=[path]))
    # Use the actual offline validator and joint passivity test before export.
    base = pt.pack(dict(id=device,source=source,stacks=[],rows=[]),
                   [dict(ranges=[[]])],True,"feasible",source,"simulated")
    table = pt.attach(table=base,converters=converters)
    loads = []
    if drivers:
        bounds = pt.read(table=table,rows=drivers)["channels"]
        calls = []
        batches = []
        for row in drivers:
            i = int(row["id"])
            refs = [c["samples"][i]["reference"] for c in converters[::2]]
            jobs,weights = _illumination(stack,row["paths"][0],refs)
            calls.extend(jobs)
            batches.append((i,weights))
        results = iter(kernel(calls))
        for (i,weights),channel in zip(batches,bounds):
            powers = [next(results)["result"]["layer_W_m"] for _ in weights]
            layers = [fsum(w*a for w,a in zip(weights,column)) for column in zip(*powers)]
            span = channel["predicted_W"]
            loads.append(dict(sample_index=i,layer_W=layers,absorbed_W=fsum(layers),offline_W=span,
                              balance_W=[x-fsum(layers) for x in span]))
    return dict(status="computed",source=source,kind="simulated",stack=stack,samples=samples,
                converters=converters,loads=loads)


def _illumination(stack,path,refs):
    ray = path["steps"][0]["ray"]
    wave = ray["wavelength_nm"]
    phases = [exp(2j*pi*r["distance_nm"]*sqrt(r["n"]**2-r["tangent_n"]**2)/wave)
              for r in refs]
    jobs,weights = [],[]
    for weight,mode in pt._modes(path):
        for j,pol in enumerate("sp"):
            incident = []
            for side,key in enumerate(("jones","counter_jones")):
                z = phases[side]*complex(*mode[key][j]) if key in mode else 0j
                if pol=="p" and not side:
                    z = -z
                incident.append([z.real,z.imag])
            jobs.append(dict(stack,task="filmports",wavelength_nm=wave,angle_deg=ray["angle_deg"],
                             polarization=pol,incident=incident))
            weights.append(weight*path["power_W"])
    return jobs,weights


if __name__=="__main__":
    import json
    import sys
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
