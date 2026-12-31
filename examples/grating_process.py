"""Synthetic lithographic bias and independent Fourier-stack holdout."""
import json
import sys
from os_photonics import order_process, solve


def inputs():
    def design(width):
        gap = (900-width)/2
        return dict(period_nm=900,layers=[dict(thickness_nm=100,
                segments=[[gap,"air"],[width,"glass"],[gap,"air"]])])
    def receiver(w):
        return dict(axis=[0,0,1],half_angle_deg=5,lines=[dict(wavelength_nm=w,
                    angle_deg=0,power_W=.001,jones=[[0,0],[1,0]])])
    independent = solve(dict(task="grating",wavelength_nm=620,period_nm=900,thickness_nm=100,
                             fill=.5,ridge_n=1.6,groove_n=1,harmonics=12,slices=96))["result"]
    power = .001*next(o["T"] for o in independent["orders"] if o["m"]==0)
    return dict(model=dict(source="synthetic glass/air",solver="rcwa",harmonics=[6,10],
                tolerance=.003,nodes=[dict(wavelength_nm=w,angle_deg=0,
                materials=dict(air=1,glass=1.6)) for w in (550,620)]),
                designs={"half":design(450),"narrow":design(230),"wide":design(710)},
                scenarios={"nominal":[{}],"biased":[dict(edges_nm=[-12,12],depth_nm=5)]},
                min_width_nm=90,min_depth_nm=80,
                requirements=[dict(receiver=receiver(550),lower_W=.0006,upper_W=.001)],
                holdouts=[dict(kind="independent_numerical",source="synthetic TE grating M12 z96",
                    scenario="nominal",receiver=receiver(620),observed_W=power,tolerance_W=1e-6)])


if __name__=="__main__":
    result = order_process.solve(**inputs())
    with open(sys.argv[1],"x") as f:
        json.dump(result,f,allow_nan=False)
    for name in result["shortlist"]:
        print(name,result["records"][name]["biased"]["checks"][0]["fine"]["collected_W"],
              result["validation"][name][0]["comparison"]["status"])
