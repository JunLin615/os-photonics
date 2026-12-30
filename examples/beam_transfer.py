"""Synthetic transfer of a split image and slit reading to the coated strip."""
import json
from math import exp, fsum, pi, sin, sqrt, erf
from pathlib import Path
from os_photonics import solve
from os_photonics.deposition import import_batch


def scenario(offset):
    root = Path(__file__).resolve().parent
    batch = import_batch(json.loads((root/"batch.json").read_text()),
                         root/"constants.csv",root/"thickness.csv")
    split = dict(axis="x",source="synthetic split",edges_mm=[-.3,0,.3],
                 left_e=[9999,10001],right_e=[9999,10001],simultaneous=True,saturated=False)
    slit = dict(axis="x",source="synthetic slit",edges_mm=[-.25,.25],
                incident_fraction=[.68268,.68270],simultaneous=True,saturated=False)
    beam = dict(power_W=1,center_x_mm=[0,.05],center_y_mm=[0,0],radius_mm=[[.46,.54],.001],
                split_sensor=split,slit_sensor=slit,
                reference_offset_mm=dict(x=offset,y=[0,0],source="synthetic image calibration"))
    area = dict(source="synthetic gradient",x_mm=[0,2],y_mm=[-.001,.001],shape=[128,1],
                slope_nm_per_mm=[37.5,0],error_nm=[0,0],gaussian=beam)
    return dict(batch,footprint=area)


def witness(center):
    # Exact linear thickness through both sites. Independent midpoint sum.
    def integrand(x):
        v = 9*sin(pi*x/4)**2
        return sqrt(2/pi)/.5*exp(-2*((x-center)/.5)**2)*v/(16+v)
    return erf(sqrt(2))*fsum(integrand((i+.5)/2048) for i in range(4096))/2048


if __name__=="__main__":
    offsets = [[0,0],[-.05,0],[-.05,-.05]]
    reports = solve([scenario(offset) for offset in offsets])
    for offset,report in zip(offsets,reports):
        data = report["result"]["scenarios"][0]["footprint"]["gaussian"]
        a,b = data["registration"]["center_mm"]
        lo,hi = data["reflected_W"]
        for shift in offset:
            assert a<=-shift<=b and lo<=witness(-shift)<=hi
        print(json.dumps(dict(offset_mm=offset,center_mm=[a,b],reflected_W=[lo,hi],
                              radius_mm=data["width_readout"]["radius_mm"])))
    assert reports[0]["result"]["scenarios"][0]["footprint"]["gaussian"]["reflected_W"][1]<.01
    assert witness(0)<.01<witness(.05)
    print("Same image, different reflection (W)",witness(0),witness(.05))
