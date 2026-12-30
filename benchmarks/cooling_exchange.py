"""Pulse ages to an independent Physics grid. #7 8238467765 and 8238475666."""
import json
import numpy as np
from os_physics import solve
from os_photonics.cooling_cells import deposit
from os_photonics.cooling_exchange import request
from os_photonics.cooling_points import observe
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
    def read(**args):
        return observe(**case,**args,order=order,gates=[[t,0] for t in ends])
    for held,source in enumerate((points,[[.327e-6,.453e-6,.389e-6],[.691e-6,.582e-6,.614e-6]])):
        point = read(points_m=source,power_W=power)
        for n in (8,12,16):
            boxes = deposit(points_m=source,power_W=power,length_m=case["length_m"],
                            cells=n,method="cubic")
            volume = read(**{k:boxes[k] for k in ("points_m","power_W","widths_m")})
            payload = request(**case,cells=n,points_m=boxes["points_m"],power_W=boxes["power_W"],
                              ends_s=ends,bath_K=300.,scale=1e8)
            probes = solve(payload["request"])["grid_probes"]
            for i,indices in enumerate(payload["indices"]):
                for j,index in enumerate(indices):
                    probe = probes[str(j)]
                    raw = (probe["history_K"][index]-300)/1e8
                    modal = probe["grid_modal"]["history_rise_K"][index]/1e8
                    truth = point["rise_K"][i,j]
                    pad = point["tail_K"][i,j]+1e-18
                    yield dict(held=held,n=n,receiver=j,end_s=ends[i],raw_K=raw,modal_K=modal,
                               point_K=truth,point_pad_K=pad,volume_K=volume["rise_K"][i,j],
                               volume_pad_K=volume["tail_K"][i,j]+1e-18,
                               agree=bool(abs(raw-modal)<=1e-16),within=bool(abs(raw-truth)+pad<=1e-12))


if __name__=="__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False),flush=True)
