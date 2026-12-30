"""Analyzer-power bounds from six normalized entries. See docs/res2.md."""
from math import sqrt
from pathlib import Path

from os_photonics.partial_mueller import analyzer_power, total_return

h = sqrt(.5)
p = [[1,0],[0,0]]
diagonal = [[h,0],[h,0]]
circular = [[h,0],[0,h]]


def case(elements,incident=p,analyzer=diagonal):
    return analyzer_power(source="synthetic exact",elements=elements,radius=0,
                          incident=incident,analyzer=analyzer)["power_over_M11"]


# Jones maps [[1,0],[±1,0]] up to common scale have identical exports.
a,b = case([1,0,0,0,0,0])
assert a==0 and abs(b-2)<1e-12
# A maximizing completion can be interior to the crossed power interval.
a,b = case([0]*6,analyzer=[[sqrt(.8),0],[sqrt(.2),0]])
assert a<1e-13 and abs(b-1)<1e-12
# Diagonal and antidiagonal quarter-wave examples. Both return (1,i).
for entries in ([0,0,0,0,1,-1],[0,0,0,0,-1,-1]):
    a,b = case(entries,diagonal,circular)
    assert max(abs(1-a),abs(1-b))<1e-12
    assert case(entries,diagonal,[[h,0],[0,-h]])[1]<1e-12

# Munkhbat et al., Zenodo 6205431. Error radius is hypothetical.
data = Path(__file__).with_name("res2_s5.txt").read_text(encoding="utf8")
nm,*elements = map(float,data.splitlines()[1].split())
assert nm==600
query = dict(elements=elements,incident=p,analyzer=diagonal,
             source="Zenodo 6205431 s5 o1 30 deg 600 nm, assumed L2 budget")
assert analyzer_power(**query)["power_over_M11"] is None
assert analyzer_power(**query,radius=0)["status"]=="incompatible"
out = analyzer_power(**query,radius=.001)
assert out["analyzer_bound"]=="outer_range"
lo,hi = out["power_over_M11"]
assert .4016<lo<.4017 and .4806<hi<.4807
print("Conditional analyzer / M11",out["power_over_M11"])

# A pure reflected Jones family [[1,z],[z,i]] for |z|=1, scaled
# uniformly to be passive. The six normalized entries do not vary.
for u,v in ((.6,.8),(.6,-.8)):
    ret = total_return(elements=[0,0,.5,-.5,.5,-.5],source="synthetic",
                       stokes_quv=[0,u,v],radius=0)
    for i,z in enumerate((-complex(h,h),complex(h,h))):
        # Choose the relative phase that maximizes the measured projection.
        e = complex(u,-v)
        value = (abs(1+z*e)**2+abs(z+1j*e)**2)/4
        assert abs(value-ret["total_over_M11"][i if u+v>0 else 1-i])<1e-12

for state,expected in (([0,0,0],[1.,1.]),([0,.5,0],[.5,1.5])):
    test = total_return(elements=[0]*6,source="synthetic",stokes_quv=state,radius=0)
    assert test["total_over_M11"]==expected
total = total_return(elements=elements,source=query["source"],stokes_quv=[0,1,0],radius=.001)
a,b = total["total_over_M11"]
assert .9642<a<.9643 and 1.0357<b<1.0358
print("Conditional return / M11",a,b)

# Full input passivity clips an ellipse to a disk, even when the
# selected incident state alone would not reveal the offending axis.
for stokes,want in (([0,1,0],.8),([0,0,1],.6),([0,h,h],h*(sqrt(.4375)+.45))):
    test = total_return(elements=[0,0,.8,0,0,0],source="synthetic calibrated M11",
                        radius=0,stokes_quv=stokes,unpolarized_return=5/9)
    lo,hi = test["power_fraction"]
    assert abs(lo-(1-want)*5/9)<1e-12 and abs(hi-(1+want)*5/9)<1e-12
    print("Passive return",stokes,lo,hi)
incompatible = total_return(elements=[.3,0,0,0,0,0],source="synthetic",
                            radius=0,stokes_quv=[0,0,0],unpolarized_return=.8)
assert incompatible["status"]=="incompatible_passivity"
assert incompatible["power_fraction"] is None


# A partially polarized source and imperfect analyzer must use
# one common Mueller completion for all incoherent components.
from os_photonics.partial_mueller import mixed_analyzer

def mixed(row,incident_state,analyzer_state):
    return mixed_analyzer(elements=row,source="synthetic",radius=0,
                          stokes_quv=incident_state,analyzer_quv=analyzer_state)["power_over_M11"]


for incident_state,analyzer_state,span in [
        ([0,.6,0],[0,.8,0],.4),([0,.8,0],[0,.6,0],.4),
        ([0,0,0],[0,0,0],0),([0,0,.6],[0,0,0],.3)]:
    low,high = mixed([0]*6,incident_state,analyzer_state)
    assert abs(low-(.5-span))<1e-10 and abs(high-(.5+span))<1e-10
for row in ([0,0,0,0,1,-1],[0,0,0,0,-1,-1],[0]*6,[.2,-.1,.4,.15,.03,-.02]):
    ends = mixed(row,[0,1,0],[0,0,-1])
    pure = case(row,diagonal,circular)
    assert max(abs(x-y) for x,y in zip(ends,pure))<1e-7
    both = total_return(elements=row,source="synthetic",radius=0,stokes_quv=[.2,.3,-.4])
    half = mixed(row,[.2,.3,-.4],[0,0,0])
    assert max(abs(2*x-y) for x,y in zip(half,both["total_over_M11"]))<1e-8
sample = dict(elements=elements,source=query["source"],stokes_quv=[.7,0,0],
              analyzer_quv=[0,.8,0])
assert mixed_analyzer(**sample)["status"]=="unknown_error"
assert mixed_analyzer(**sample,radius=0)["status"]=="incompatible"
conditional = mixed_analyzer(**sample,radius=.001)
assert conditional["analyzer_bound"]=="outer_range"
print("Mixed analyzer / M11",conditional["power_over_M11"])

# The denominator changes with the same hidden polarization response.
from os_photonics.partial_mueller import reflected_share
test = dict(elements=[0]*6,source="synthetic",stokes_quv=[0,.6,0],
            analyzer_quv=[.8,0,0],radius=0)
fraction = reflected_share(**test)
assert abs(fraction["total_lower_over_M11"]-.4)<1e-10
assert max(abs(a-b) for a,b in zip(fraction["share"],[.26,.74]))<1e-9
dark = reflected_share(**dict(test,stokes_quv=[0,1,0]))
assert dark["share"] is None and dark["share_bound"]=="unresolved_denominator"
neutral = reflected_share(**dict(test,analyzer_quv=[0,0,0]))
assert neutral["share"]==[.5,.5]
assert reflected_share(**sample)["share"] is None
observed = reflected_share(**sample,radius=.001)
assert observed["share_bound"]=="outer_range"
print("Common reflected share",fraction["share"],observed["share"],
      observed["total_lower_over_M11"])

# Absolute return can exclude a dark state. A passive single-port
# response with unpolarized return .8 returns at least .6 for every state.
import json
import subprocess
import sys
command = dict(test,stokes_quv=[0,1,0],unpolarized_return=.8,reflected_share=True)
bright = json.loads(subprocess.check_output(
    [sys.executable,"-I","-m","os_photonics.partial_mueller"],
    input=json.dumps(command),text=True))
assert abs(bright["total_lower_over_M11"]-.75)<1e-10
assert max(abs(a-b) for a,b in zip(bright["share"],[.1,.9]))<1e-8
bad = reflected_share(**dict(test,elements=[1,0,0,0,0,0],unpolarized_return=.8))
assert bad["status"]=="incompatible_passivity" and bad["share"] is None
print("Calibrated reflected share",bright["total_lower_over_M11"],bright["share"])

# Synthetic simultaneous complementary counts. Two equal-split standards
# at different fluxes identify the ratio, a quarter split separates darks.
from os_photonics.analyzer_counts import compare


def counts(T,C,share,split="fit"):
    return dict(T=[T,T],C=[C,C],share=[share,share],split=split,saturated=False)


priors = dict(source="synthetic complementary ports",gain_ratio=[1,3],
              dark_T=[0,15],dark_C=[0,10])
standards = [counts(110,55,.5),counts(210,105,.5),counts(60,80,.25)]
target = counts(90,65,.4,"holdout")
known = compare(**priors,readings=standards+[target])
assert known["joint_calibration"]==dict(gain_ratio=2,dark_T=10,dark_C=5)
assert known["holdout"][0]["inferred_share"]==[.4,.4]
assert compare(**priors,readings=standards+[counts(90,65,.5),target])["status"]=="fit_mismatch"
for change in (dict(T=[15,20]),dict(saturated=True),dict(saturated=None)):
    assert compare(**priors,readings=standards+[dict(target,**change)])["status"]=="unresolved"

# Each row alone agrees, but opposite endpoints require incompatible gains.
conflict = dict(source="synthetic gain drift",gain_ratio=[.5,2],dark_T=[0,0],dark_C=[0,0],
                readings=[dict(counts(100,100,.5),T=[80,120]),
                          counts(80,100,.5,"holdout"),counts(120,100,.5,"holdout")])
joint = json.loads(subprocess.check_output(
    [sys.executable,"-I","-m","os_photonics.analyzer_counts"],
    input=json.dumps(conflict),text=True))
assert joint["fit_gain_ratio"]==[.8,1.2] and joint["status"]=="holdout_mismatch"
assert all(row["intersects"] for row in joint["holdout"])
assert [row["inferred_share"] for row in joint["holdout"]]==[[.4,.5],[.5,.6]]
print("Synthetic common gain",joint["fit_gain_ratio"],joint["status"])

# Conditional ReS2 model interval, synthetic counts only. No new measurement.
noisy = [dict(row,T=[row["T"][0]-1,row["T"][0]+1]) for row in standards]
test_counts = dict(counts(110,55,.5,"holdout"),share=observed["share"],C=[54,56])
uncertain = compare(**dict(priors,source=query["source"]+" with synthetic counts"),
                    readings=noisy+[test_counts])
held = uncertain["holdout"][0]
assert uncertain["status"]=="not_excluded"
for value,point,C in zip(held["inferred_share"],held["endpoints"],[56,54]):
    # Independently replay both endpoint calibrations in detector coordinates.
    gain,offset,dark = point["gain_ratio"],point["dark_T"],point["dark_C"]
    for row in noisy:
        f = row["share"][0]
        T = offset+gain*f/(1-f)*(row["C"][0]-dark)
        assert row["T"][0]-1e-11<=T<=row["T"][1]+1e-11
    optical_T = (110-offset)/gain
    assert abs(optical_T/(optical_T+C-dark)-value)<1e-12
print("Synthetic counts with calibration uncertainty",held["inferred_share"])

# One stationary beam, variable analyzer. Both channel gains and offsets
# stay fixed. The total flux may no longer change from row to row.
from os_photonics.analyzer_state import compare as stationary


def frame(axis,t,c,split="fit"):
    return dict(analyzer_quv=axis,T=[t,t],C=[c,c],split=split,saturated=False)


stable = dict(source="synthetic stationary beam",full_T=[180,240],full_C=[180,240],
              dark_T=[0,10],dark_C=[0,10])
fit = [frame([1,0,0],150,50),frame([-1,0,0],50,150)]
baseline = stationary(**stable,readings=fit+[frame([0,1,0],100,100,"holdout")])
drift = stationary(**stable,readings=fit+[frame([0,1,0],120,120,"holdout")])
assert baseline["status"]=="not_excluded" and drift["status"]=="holdout_mismatch"
span = drift["holdout"][0]["share"]
assert span==baseline["holdout"][0]["share"]
assert max(abs(v-(.5+k*sqrt(3)/4)) for v,k in zip(span,(-1,1)))<2**-32
for witness,want in zip(drift["holdout"][0]["endpoints"],span):
    q,u,v = witness["stokes_quv"]
    assert q*q+u*u+v*v<=1+1e-13 and abs((1+u)/2-want)<=2**-32
    for row in fit:
        for channel,sign in [("T",1),("C",-1)]:
            detector = witness[channel]
            value = detector["dark"]+detector["full"]*(1+sign*row["analyzer_quv"][0]*q)/2
            assert abs(value-row[channel][0])<1e-10
print("Stationary share and common-mode flux drift",span,drift["status"])

# Each holdout admits a physical polarization with the fit row. Together
# they require Q,U,V = .8,.5,.5 with squared degree 1.14.
fixed = dict(source="synthetic fixed calibration",full_T=[200,200],full_C=[200,200],
             dark_T=[0,0],dark_C=[0,0])
records = [frame([1,0,0],180,20),frame([0,1,0],150,50,"holdout"),
           frame([0,0,1],150,50,"holdout")]
polar = json.loads(subprocess.check_output(
    [sys.executable,"-I","-m","os_photonics.analyzer_state"],
    input=json.dumps(dict(fixed,readings=records)),text=True))
assert all(r["not_excluded"] for r in polar["holdout"])
assert polar["status"]=="holdout_mismatch" and polar["joint_witness"] is None
assert stationary(**fixed,readings=[*records,dict(records[0],T=[181,181])])["status"]=="fit_mismatch"
assert stationary(**fixed,readings=[dict(records[0],saturated=True),records[1]])["status"]=="unresolved"
print("Stationary polarization",polar["status"])

# Same synthetic drift, now with contemporaneous relative flux information.
from os_photonics.analyzer_state import monitored


def monitor_frame(row,low,high):
    return dict(row,monitor=[low,high],synchronous=True)


optical = dict(source="synthetic synchronous monitor",monitor_per_T=[.5,2],gain_ratio=1)
references = [monitor_frame(row,200,200) for row in fit]
increased = monitor_frame(frame([0,1,0],120,120,"holdout"),230,250)
tracked = json.loads(subprocess.check_output(
    [sys.executable,"-I","-m","os_photonics.analyzer_state"],
    input=json.dumps(dict(optical,readings=references+[increased])),text=True))
assert tracked["status"]=="not_excluded" and tracked["holdout"][0]["share"]==span
assert tracked["joint_witness"]["monitor_per_T"]==1
assert tracked["joint_witness"]["frames"][-1]["monitor"]==[240,240]
wrong = monitored(**optical,readings=references+[dict(increased,monitor=[199,201])])
assert wrong["status"]=="holdout_mismatch"
late = monitored(**optical,readings=references+[dict(increased,synchronous=False)])
assert late["status"]=="unresolved"

# Q=0 from fit. T and C would need two different flux values, each in
# the allowed monitor interval. Only one true flux is available per frame.
balanced = monitor_frame(frame([1,0,0],100,100),200,200)
opposed = monitor_frame(frame([1,0,0],120,80,"holdout"),160,240)
impossible = monitored(**optical,readings=[balanced,opposed])
assert impossible["status"]=="holdout_mismatch"
print("Synchronous monitor",tracked["status"],wrong["status"],impossible["status"])

# A dark port can coexist with a positive monitor. Correct the second
# port for a 2:1 gain ratio before comparing to the common monitor.
dark_rows = [monitor_frame(frame([1,0,0],200,0),100,100),
             monitor_frame(frame([-1,0,0],0,120,"holdout"),120,120)]
pure = monitored(**dict(optical,gain_ratio=2),readings=dark_rows)
assert pure["joint_witness"]["stokes_quv"]==[1,0,0]
assert pure["joint_witness"]["monitor_per_T"]==.5

# Independent linear optical reference. A single cosine measurement
# leaves two distinct relative angle branches. The middle of their
# predicted power hull can be impossible.
from os_photonics.analyzer_axis import compare as roll_test


def reference(angle,value,split="fit"):
    return dict(analyzer_deg=angle,reference_deg=0,share=[value,value],split=split)


single = dict(source="synthetic rotating linear reference",contrast=[.8,.8],
              readings=[reference(0,.7),reference(45,.5,"holdout")])
ambiguous = json.loads(subprocess.check_output(
    [sys.executable,"-I","-m","os_photonics.analyzer_axis"],
    input=json.dumps(single),text=True))
assert ambiguous["status"]=="holdout_mismatch"
assert ambiguous["absolute_deg"]==[[-90,90]]
assert len(ambiguous["relative_deg"])==2
for region,expected in zip(ambiguous["relative_deg"],(-30,30)):
    assert max(abs(angle-expected) for angle in region)<1e-10
prediction = ambiguous["holdout"][0]
assert not prediction["not_excluded"]
assert max(abs(x-(.5+s*sqrt(3)/5)) for x,s in zip(prediction["share_hull"],(-1,1)))<1e-9
print("Relative zero branches",ambiguous["relative_deg"],prediction)

# Two distinct settings identify contrast and relative roll. The
# independent laboratory uncertainty is still present in the answer.
pair = dict(source=single["source"],contrast=[0,1],
            readings=[reference(0,.8),reference(45,.1),reference(90,.2,"holdout")])
free = roll_test(**pair)
known = roll_test(**pair,reference_roll_deg=[-2,2])
assert known["status"]=="not_excluded" and known["contrast_hull"][0]>1-1e-9
assert free["relative_deg"]==known["relative_deg"] and free["absolute_deg"]==[[-90,90]]
from math import atan2,degrees
center = degrees(atan2(.8,.6))/2
assert max(abs(x-(center+d)) for x,d in zip(known["absolute_deg"][0],(-2,2)))<1e-10
wrapped = roll_test(**pair,reference_roll_deg=[61,65])
assert len(wrapped["absolute_deg"])==2
assert wrapped["absolute_deg"][0][0]==-90 and wrapped["absolute_deg"][1][1]==90
flat = roll_test(**dict(pair,readings=[reference(0,.5),reference(45,.5),
                                      reference(90,.5,"holdout")]))
assert flat["relative_deg"]==[[-90,90]] and flat["contrast_hull"][1]<1e-9
print("Relative and absolute zero",known["relative_deg"],known["absolute_deg"])
