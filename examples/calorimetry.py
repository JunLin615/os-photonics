"""Synthetic 10 s optical exposure and independent two-site calibration."""
from math import exp
from os_photonics import solve
from os_photonics.calorimetry import infer
from os_physics import solve as thermal

case = {"task":"film","wavelength_nm":600,"polarization":"s","substrate_n":1,"layers":[{"n":[1,0.0000016],"thickness_nm":600}]}
film = solve(case)["result"]
incident = .1
specimen = incident*film["A"]
mount,escape = 3e-6,5e-6
# Split the transmitted power after the film, with no optical feedback.
collected = incident*film["T"]-mount-escape
missing = incident-incident*film["R"]-collected
assert abs(missing-specimen-mount-escape)<1e-15
times = [0.,1.,10.,15.]


def history(x,y):
    out = thermal(dict(kind="thermal",integrator="exponential",times_s=times,
                  power_W=[0.,0.],extra_power_W=[[x,y],[x,y],[0.,0.]],
                  links=[[0,1,2e-4]],capacity_J_K=[.001,.001],initial_K=[300.,300.],
                  convection=[[0,.0001,300.],[1,.0001,300.]]))
    assert abs(sum(row["input_J"] for row in out["intervals"])-10*(x+y))<1e-14
    return [row[0]-300. for row in out["history_K"][1:]]


trace = history(specimen,mount)
sample_cal,holder_cal = history(1e-5,0.),history(0.,1e-5)
rows = []
for t,u,v,h in zip(times[1:],sample_cal,holder_cal,trace):
    # Diagonalize the symmetric two-mass circuit analytically.
    def mode(g):
        return (1-exp(-min(t,10)*g/.001))*exp(-max(0,t-10)*g/.001)/(2*g)
    a,b = mode(.0001),mode(.0005)
    assert max(abs(u/1e-5-a-b),abs(v/1e-5-a+b))<1e-6
    assert abs(h-(a+b)*specimen-(a-b)*mount)<1e-11
    band = lambda x: [x/1e-5-2,x/1e-5+2]
    rows.append(dict(source="synthetic 10 µW substitution per site",time_s=t,
                     specimen_K_W=band(u),mount_K_W=band(v)))
readings = [dict(r,saturated=False,rise_K=[t-1e-5,t+1e-5]) for r,t in zip(rows,trace)]
args = dict(source="synthetic normal 600 nm, 0.1 W, on [0,10] s",
            missing_W=[missing-1e-8,missing+1e-8])
end = infer(**args,readings=[readings[1]])
assert end["specimen_W"][0]==end["mount_W"][0]==0
assert end["specimen_W"][1]>3.57e-6 and end["mount_W"][1]>6.85e-6
both = infer(**args,readings=readings[:2],holdout=rows[2:])
for key,truth in [("specimen_W",specimen),("mount_W",mount),("unassigned_W",escape)]:
    lo,hi = both[key]
    assert 0<lo<truth<hi and hi-lo<.15e-6
low,high = both["holdout"][0]["predicted_K"]
assert low<trace[2]<high and high-low<.00015
assert infer(**args,readings=[dict(readings[0],saturated=True)])["status"]=="unresolved"
assert infer(**args,readings=[dict(readings[0],rise_K=[1.,2.])])["status"]=="inconsistent"
print("Thermal calibration",missing,end["specimen_W"],both["specimen_W"],
      both["mount_W"],both["unassigned_W"],[low,trace[2],high])


# An affine sensor with unknown gain. The three readings share the
# same uncertain zero at a given timestamp. Simulate actual 5 µW shots.
from os_photonics.calorimetry import substitution
import json
import subprocess
import sys

def volts(rise):
    value = .5+2*rise
    return [value-2e-6,value+2e-6]

heater = 5e-6
raw = [dict(source="synthetic common baseline",time_s=t,saturated=False,
            specimen_V=volts(a),mount_V=volts(b),baseline_V=[.4998,.5002],
            illuminated_V=volts(h))
       for t,a,b,h in zip(times[1:3],history(heater,0.),history(0.,heater),trace)]
request = dict(**args,heater_W=heater,readings=raw)
shared = substitution(**request)
process = subprocess.check_output([sys.executable,"-m","os_photonics.calorimetry"],
                                  input=json.dumps(request),text=True)
assert json.loads(process)==json.loads(json.dumps(shared))
for key,truth in [("specimen_W",specimen),("mount_W",mount)]:
    lo,hi = shared[key]
    assert 0<lo<truth<hi and hi-lo<3e-8
# Exact equal substitution at either site. The baseline coefficient
# vanishes on x+y=heater. Calibrations swap across observations.
test = [dict(time_s=t,source="synthetic branch check",saturated=False,
             baseline_V=[-.125,.125],specimen_V=[a,a],mount_V=[b,b],
             illuminated_V=[1.5-1e-13,1.5+1e-13]) for t,a,b in [(1,1.,2.),(2,2.,1.)]]
boundary = substitution(source="synthetic",missing_W=[0,2],heater_W=1,readings=test)
assert len(boundary["regions"])==2
assert max(abs(v-.5) for v in boundary["specimen_W"])<1e-12
print("Shared baseline W",shared["specimen_W"],shared["mount_W"])


# Independent spectral study. The calibrated two-site fixture is reused,
# not the film or its incident power. x=(wavelength_nm-500)/2.
# R=.9(1-x), T=.9x, A=.04(1+x), mount=.02, escape=.04(1-x).
def spectral_check():
    power = 100e-6
    q = solve({"task":"examples"})["spectralbalance"]
    blue,red = [r["response"] for r in q["readings"]]
    uniform = q["target"]["response"]
    optical = [dict(r,value=.6) for r in q["readings"]]
    optical.append(dict(id="total",quantity="missing",response=uniform,
                        value=.1,abs_error=.0001))
    study = dict(q,source="synthetic 500-502 nm, same collection, 10 s shots",
                 collection="partial",target=dict(quantity="A",response=red))
    def estimate():
        result = solve(dict(study,readings=optical))["result"]
        assert result["status"]=="outer_only"
        return result["range"]
    before = estimate()
    def run(mean_x):
        x = power*.04*(1+mean_x)
        y = power*.02
        escaped = power*.04*(1-mean_x)
        assert abs(x+y+escaped-.1*power)<1e-18
        values = history(x,y)
        data = [dict(r,saturated=False,rise_K=[v-1e-5,v+1e-5])
                for r,v in zip(rows,values)]
        fit = infer(source="synthetic 100 µW, flat 10 s, missing fraction .1000±.0001",
                    missing_W=[power*.0999,power*.1001],readings=data[:2],holdout=rows[2:])
        assert fit["status"]=="compatible"
        for key,v in [("specimen_W",x),("mount_W",y),("unassigned_W",escaped)]:
            a,b = fit[key]
            assert a<=v<=b
        a,b = fit["holdout"][0]["predicted_K"]
        assert a<=values[2]<=b
        return [v/power for v in fit["specimen_W"]]
    for name,response,mean in [("flat",uniform,.5),("blue",blue,1/3)]:
        a,b = run(mean)
        optical.append(dict(id=name,quantity="A",response=response,
                            value=(a+b)/2,abs_error=(b-a)/2))
    after = estimate()
    # Red density = 2 * flat density - blue density for ANY absorption.
    m,n = optical[-2:]
    center = 2*m["value"]-n["value"]
    radius = 2*m["abs_error"]+n["abs_error"]
    assert center-radius-1e-8<=after[0]<1/15<after[1]<=center+radius+1e-8
    hold = run(2/3)
    assert hold[0]<1/15<hold[1]
    assert after[1]-after[0]<.01<before[1]-before[0]
    print("Red-weighted specimen absorption",before,after,hold)
spectral_check()
