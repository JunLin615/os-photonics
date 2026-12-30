"""Detector memory on saved cells, exact grid and continuous volume. #7 8238511999."""
import json
from os_physics import solve
from os_photonics.cooling_cells import deposit
from os_photonics.cooling_exchange import request, activate
from os_photonics.cooling_points import track
from os_photonics.utilities import guide


def study():
    case = guide("cooling_points")["example"]
    case.pop("source")
    points = case.pop("points_m")
    power = case.pop("power_W")
    case.pop("gates")
    order = case.pop("order")
    case["receivers_m"].append([[.21e-6,.64e-6],[.36e-6,.84e-6],[.28e-6,.69e-6]])
    case["offsets_s"].append(1e-9)
    ends = [4e-9,17e-9,32e-9]
    taus = [.5e-9,1.7e-9,5e-9,50e-9]
    for held,src in enumerate((points,[[.327e-6,.453e-6,.389e-6],[.691e-6,.582e-6,.614e-6]])):
        for n in (8,12,16):
            boxes = deposit(points_m=src,power_W=power,length_m=case["length_m"],
                            cells=n,method="cubic")
            payload = request(**case,cells=n,points_m=boxes["points_m"],power_W=boxes["power_W"],
                              ends_s=ends,bath_K=300.,scale=1e8)
            req = payload["request"]
            req["grid_probes"] = {f"{j}-{i}":dict(box,lag_s=tau,modes_xyz=[order]*3)
                                  for j,box in req["grid_probes"].items()
                                  for i,tau in enumerate(taus)}
            probes = solve(req)["grid_probes"]
            for i,tau in enumerate(taus):
                def read(**args):
                    return track(**case,**args,order=order,gates=[[t,0.] for t in ends[1:]],
                                 activation_s=ends[0],initial_K=[0.]*3,tau_s=tau)
                point = read(points_m=src,power_W=power)
                box = read(**{k:boxes[k] for k in ("points_m","power_W","widths_m")})
                for j,start in enumerate(payload["indices"][0]):
                    row = probes[f"{j}-{i}"]
                    args = dict(times_s=req["times_s"],start=start,initial_rise_K=0.,
                                lag_s=tau,scale=payload["scale"])
                    saved = activate(**args,indicated_K=row["indicated_K"],baseline_K=300.)
                    grid,series = [activate(**args,indicated_K=r["indicated_rise_K"],baseline_K=0.,
                                            radius_K=r["indicated_radius_K"])
                                   for r in (row["grid_modal"],row["series"])]
                    for k,end in enumerate(ends[1:]):
                        ix = payload["indices"][k+1][j]-start
                        actual,volume = grid["rise_K"][ix],series["rise_K"][ix]
                        y = point["rise_K"][k,j]
                        diff = abs(volume-box["rise_K"][k,j])
                        yield dict(held=held,n=n,tau_s=tau,receiver=j,end_s=end,
                                   saved_K=saved["rise_K"][ix],grid_K=actual,series_K=volume,
                                   series_pad_K=series["radius_K"][ix],volume_K=box["rise_K"][k,j],
                                   volume_pad_K=box["tail_K"][k,j],point_K=y,
                                   point_pad_K=point["tail_K"][k,j],agreement_K=diff,
                                   agree=bool(diff<=1e-16),
                                   within=bool(abs(actual-y)+point["tail_K"][k,j]+1e-18<=1e-12))


if __name__=="__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False),flush=True)
