"""Spectral analyzer limits and orthogonal axes."""
from copy import deepcopy
from fractions import Fraction as F
from os_photonics.pupil_contrast import select, _basis
from os_photonics.pupil_meter import compare

axes = [[0,0,1],[0,0,-1]]
args = dict(offsets_nm=[-4,8],scale_nm=8,mixture_axes=axes,slope=.02,curvature=-.03,
            points=[[1,0,0,0],[0,1,0,0]])
assert select(**args)==dict(contrast=[1,-1,1,-1],ideal_gap=[1.,1.])
assert select(**dict(args,points=[[1,0,0,0]]*2))["ideal_gap"]==[0.,0.]
# For a linear ramp on [0,1], under the two normalized hats the
# third raw moments are 1/10 and 2/5, respectively.
vectors = list(_basis([F(0),F(1)],axes,[0,0,1,1]))
assert vectors[0]==(F(1,3),F(1,6),F(1,10)) and vectors[3]==(F(2,3),F(1,2),F(2,5))
for change in (dict(mixture_axes=[axes[0],axes[0]]),dict(scale_nm=4),
               dict(curvature=-1),dict(points=[[0,0,0,0]]*2)):
    try:
        select(**dict(args,**change))
    except ValueError:
        continue
    raise AssertionError(change)

def frame(key):
    return dict(id=key,split=key,T=750000,C=250000,component="V",order=0,
                dark=dict(id="d"+key,T=0,C=0,duration_ratio=10),visibility=[.5,.5])

meter = dict(source="synthetic",kind="synthetic",offsets_nm=[-4,8],scale_nm=8,anchor_nm=500,
             mixture_axes=axes,knot_fractions=None,compensation_nm=490,
             response_W=[1,0,1,0],frames=[frame("fit"),frame("holdout")],
             risk=.01,stationary=True,core_only=True,stable_dark=True,balanced_gain=True,
             simultaneous=True,unsaturated=True,independent_poisson=True)
contrast = deepcopy(meter)
for row in contrast["frames"]:
    row.update(component="contrast",contrast=[1,-1,1,-1])
assert compare(**meter)==compare(**contrast)
print("Complementary analyzer checks passed")

from os_photonics.pupil_contrast import match
unit = dict(offsets_nm=[-4,8],scale_nm=8,mixture_axes=axes,slope=0,curvature=0)
ideal = match(**unit,response_W=[2,-2,2,-2,1],outside_totals=["1/2"],limit=.5)
assert ideal["contrast"]==[.5,-.5,.5,-.5] and ideal["outside_contrast"]==[.5]
assert F(ideal["scale_per_W"])==F(1,4) and ideal["rounding_W"]==0
# Analytic linear interpolation solution on two hats.
ramp = match(**unit,response_W=[0,0,1,-1])
assert ramp["contrast"]==[-.5,.5,1,-1] and F(ramp["scale_per_W"])==F(1,2)
for issue in (dict(response_W=[0]*4),dict(limit=1.1),dict(outside_totals=[0])):
    try:
        match(**dict(dict(unit,response_W=[1]*4),**issue))
    except ValueError:
        continue
    raise AssertionError(issue)
print("Power-matched analyzer checked")

from os_photonics.pupil_attenuation import design
attenuated = design(**unit,response_W=[2,0,2,0,1],outside_totals=["1/2"])
assert attenuated["throughput"]==[0.,1.]
assert attenuated["photon_total"]==[0.,1.]
assert attenuated["component_totals"]==["1","0","1","0","1/2"]
for row in attenuated["channels"]:
    t,c = F(row["T"]),F(row["C"])
    assert t>=0 and c>=0 and t+c==abs(t-c)
full = design(**unit,response_W=[2,0,2,0,1],outside_totals=["1/2"],floor=1)
assert full["throughput"]==[1.,1.] and full["photon_total"]==[.5,1.]
assert full["scale_per_W"]==attenuated["scale_per_W"]
print("Passive channel and throughput checks passed")
