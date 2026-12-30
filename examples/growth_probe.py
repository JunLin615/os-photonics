"""Select a synthetic finite slit before generating the follow-up datum."""
import cmath
import json
import math
from os_photonics import solve


def power(w):
    n = 2+.03j
    p = cmath.exp(2j*math.pi*110*n/w)
    r = (1-n)/(1+n)
    return dict(R=abs(r*(1-p*p)/(1-r*r*p*p))**2,
                T=abs((1-r*r)*p/(1-r*r*p*p))**2)


def row(key, wavelengths, quantity="T", error=.005):
    samples = [dict(weight=1, angle_deg=0, polarization="s", wavelength_nm=w)
               for w in wavelengths]
    return dict(id=key, stage=1, specimen="witness", samples=samples, quantity=quantity,
                abs_error=error, split="probe")


def read(setting, split="fit"):
    values = [power(s["wavelength_nm"])[setting["quantity"]] for s in setting["samples"]]
    return dict(setting, value=sum(values)/len(values), split=split)


fit = [read(row(key,[600],key,.001)) for key in "RT"]
probes = [row(str(w),[w-2,w,w+2]) for w in (450,500,530,550,600,620,650,700)]
case = dict(task="growthcover", method="taylor", source="synthetic", kind="synthetic",
            instrument="equal three-line slit", witness=dict(substrate_n=1),
            layers=[dict(n=2,range_nm=[20,190])], extinction=dict(stage=1,range=[0,.1],resolution=.0002),
            max_boxes=8192, resolution_nm=.125)


def choose(settings):
    return solve(dict(case, observations=fit+settings, plan=dict(stage=1,count=1)))["result"]["design"]


plan = choose(probes)
assert plan["selected"] == ["700"] and .10 < plan["margin"] < .101
assert choose([dict(p,abs_error=.06) for p in probes])["status"] == "inconclusive"
chosen = next(p for p in probes if p["id"] == plan["selected"][0])
new = read(chosen)
check = read(row("hold",[530],error=.001),"holdout")
result = solve(dict(case, observations=fit+[new,check]))["result"]
ranges = [b["range_nm"][0] for b in result["boxes"]]
assert ranges and all(109 < a <= b < 111 for a,b in ranges)
assert not result["predictions"][0]["excluded"]
print(json.dumps(dict(probe_nm=chosen["id"],margin=plan["margin"],observed=new["value"],
                      thickness_nm=[min(a for a,b in ranges),max(b for a,b in ranges)],
                      holdout=result["predictions"])))


# Same wavelength, compare ideal coherent ports at a fixed substrate plane.
def port(i, fixed=True):
    n = 2+.03j
    p = cmath.exp(2j*math.pi*110*n/600)
    r = (1-n)/(1+n)
    reflected = r*(1-p*p)/(1-r*r*p*p)
    if fixed:
        reflected *= cmath.exp(-4j*math.pi*110/600)
    return abs(reflected+1j**i)**2/4


steps = [dict(row("phase"+str(i),[600],"fringe"),reference_plane="substrate",phase_rad=i*math.pi/2)
         for i in range(4)]
assert choose(steps)["status"] == "inconclusive"
two = solve(dict(case,observations=fit+steps,plan=dict(stage=1,count=2)))["result"]["design"]
assert two["selected"] == ["phase1","phase2"] and two["margin"] > .053
for fixed in (True,False):
    frames = [dict(steps[i],split="fit",value=port(i,fixed)) for i in (1,2)]
    result = solve(dict(case,observations=fit+frames+[check]))["result"]
    if fixed:
        assert result["boxes"] and all(109<b["range_nm"][0][0]<=b["range_nm"][0][1]<111
                                       for b in result["boxes"])
        assert not result["predictions"][0]["excluded"]
    else:
        assert result["status"] == "excluded"
    print(json.dumps(dict(substrate_reference=fixed,ports=[f["value"] for f in frames],
                          status=result["status"],margin=two["margin"])))


# A rectangular exposure integrates the reference arm, without reducing
# either arm's own intensity. All motion values are synthetic.
for h in (75,150):
    motion = dict(history_s_nm=[[0,-h],[.5,h],[1,-h]], source="synthetic",
                  clock="common",frame="normal vacuum reference",positive="away",
                  window_s=[0,1],interpolation="linear")
    swept = [dict(s,reference_motion=motion) for s in steps]
    two = solve(dict(case,observations=fit+swept,plan=dict(stage=1,count=2)))["result"]["design"]
    assert (two["status"] == "separated") == (h==75)
    dc = (1+power(600)["R"])/4
    limit = 4*math.pi*h/600
    contrast = math.sin(limit)/limit
    frames = [dict(swept[i],split="fit",value=dc+contrast*(port(i)-dc)) for i in (1,2)]
    fit_result = solve(dict(case,observations=fit+frames))["result"]
    assert fit_result["boxes"]
    assert any(b["range_nm"][0][0]<50 for b in fit_result["boxes"]) == (h==150)
    print(json.dumps(dict(reference_peak_nm=h,margin=two["margin"],dc=dc)))

# Restore a nonzero phasor at the full-cycle null with a common gate.
motion["gate"] = dict(source="synthetic",interpolation="linear",transmission=[0,1,0])
steps = [dict(s,reference_motion=motion) for s in steps]
pair = solve(dict(case,observations=fit+steps,plan=dict(stage=1,count=2)))["result"]["design"]
assert pair["status"] == "separated" and .009 < pair["margin"] < .010
print(json.dumps(dict(gated_phases=pair["selected"],gap=pair["margin"])))

# The planned phase pair is fixed before the synthetic counts.
# C=i/pi, so the new cross term uses the next quadrature of the static port.
from os_photonics.count_limits import solve as count_limits

assert pair["selected"]==["phase0","phase1"]
fractions = [dc+(port(i+1)-dc)/math.pi for i in (0,1)]
def family(frames):
    return count_limits(source="synthetic calibrated photon budgets",kind="synthetic",
                        alpha=.05,linear_poisson=True,frames=frames)


for full in (100,1000000):
    scale = full/2  # common triangular gate on both arms
    raw = [dict(id=steps[i]["id"],count=round(scale*x),scale_counts=[scale]*2,
                dark_counts=[0,0]) for i,x in enumerate(fractions)]
    intervals = family(raw)["rows"]
    observations = []
    for i,item in enumerate(intervals):
        a,b = item["fraction"]
        assert a<fractions[i]<b
        observations.append(dict(steps[i],split="fit",value=(a+b)/2,abs_error=(b-a)/2+1e-14))
    out = solve(dict(case,observations=fit+observations))["result"]
    ranges = [box["range_nm"][0] for box in out["boxes"]]
    assert any(a<=110<=b for a,b in ranges)
    assert any(a<50 for a,b in ranges)==(full==100)
    print("Gated counts",full,intervals,len(ranges))
zero = dict(id="zero",count=0,scale_counts=[100,100],dark_counts=[0,0])
assert abs(family([zero])["rows"][0]["fraction"][1]-math.log(40)/100)<1e-14
assert family([dict(zero,dark_counts=[5,6])])["status"]=="incompatible"
# Direct enumeration under a fixed mean, independent of the inversion.
all_counts = [family([dict(zero,count=i)])["rows"][0]["fraction"] for i in range(101)]
for mean in (.5,5.,20.):
    mass = math.exp(-mean)
    covered = 0.
    for i,limits in enumerate(all_counts):
        if limits and limits[0]<=mean/100<=limits[1]:
            covered += mass
        mass *= mean/(i+1)
    assert covered>=.95


# A simultaneous monitor is itself a count. Condition on the pair sum.
monitor = dict(id="comparison",count=100,reference_count=4,unit_ratio=[50,50],
               independent_dark_free=True)
wide = family([monitor])["rows"][0]["fraction"]
known = family([dict(zero,count=100,scale_counts=[200,200])])["rows"][0]["fraction"]
assert .1584<wide[0]<.1585 and wide[1]==1 and known[1]<.7
print("Monitor uncertainty",wide,known)
empty = dict(monitor,count=0,reference_count=0)
assert family([empty])["rows"][0]["fraction"]==[0.,1.]
no_signal = family([dict(empty,reference_count=8)])["rows"][0]["signal_probability"]
assert abs(no_signal[1]-(1-.025**(1/8)))<1e-14

# Independently sum the exact conditional binomial distribution.
for size in (5,25):
    limits = [family([dict(monitor,count=k,reference_count=size-k,
                           unit_ratio=[1,1])])["rows"][0]["fraction"]
              for k in range(size+1)]
    for true in (.1,.5,1.):
        prob = true/(1+true)
        coverage = sum(math.comb(size,j)*prob**j*(1-prob)**(size-j)
                       for j,r in enumerate(limits) if r and r[0]<=true<=r[1])
        assert coverage>=.95


# Synthetic raw counts at the expected values, with different dark rates.
def exposed(t):
    return dict(id="raw",count=15000,reference_count=11000,unit_ratio=[1,1],
                stable_background=True,
                signal_dark=dict(count=round(10000*t),duration_ratio=t),
                reference_dark=dict(count=round(1000*t),duration_ratio=t))


short,long = [family([exposed(t)])["rows"][0]["fraction"] for t in (.01,100)]
assert .09785<short[0]<.09787 and .99421<short[1]<.99424
assert .44273<long[0]<.44275 and .56168<long[1]<.56170
off_upper = family([exposed(.01)])["rows"][0]["reference"]["dark_on_scale"][1]*.01
assert off_upper>20 and abs(off_upper-10+10*math.log(10/off_upper)-math.log(160))<1e-12
print("On/off monitor",short,long)
# Equal duration and all-zero exposures have upper mean log(8/alpha).
dark_zero = dict(count=0,duration_ratio=1)
blank = dict(exposed(1),count=0,reference_count=0,
             signal_dark=dark_zero,reference_dark=dark_zero)
row = family([blank])["rows"][0]
assert row["fraction"]==[0.,1.] and abs(row["signal"]["net"][1]-math.log(160))<1e-13
assert family([dict(blank,signal_dark=dict(count=100,duration_ratio=1))])["status"]=="incompatible"
assert family([dict(blank,count=1000)])["status"]=="incompatible"
# Different clocks for the two dark runs and a bounded gain calibration.
mixed = dict(exposed(100),reference_dark=exposed(.01)["reference_dark"],unit_ratio=[.9,1.1])
a,b = family([mixed])["rows"][0]["fraction"]
assert abs(a-4581.28369334/11039.05202156/1.1)<1e-10
assert abs(b-5425.41548522/8298.52385235/.9)<1e-10
for bad in (dict(blank,independent_dark_free=True),dict(blank,stable_background=False),
            dict(blank,signal_dark=dict(count=-1,duration_ratio=1))):
    try:
        family([bad])
    except ValueError:
        continue
    raise AssertionError("unsafe background declaration")


# One synthetic stable optical setting. Inspect cumulative totals repeatedly.
def stream(k,m):
    frame = dict(monitor,count=k,reference_count=m-k,unit_ratio=[1,1],
                 constant_mark_stream=True)
    return family([frame])["rows"][0]["fraction"]


trace = [stream(k,3*k) for k in (10,100,1000)]
assert all(r[0]<.5<r[1] for r in trace)
assert trace[0][1]==1 and .74962<trace[1][1]<.74963 and .57634<trace[2][1]<.57635
print("Sequential throughput",trace)
# Exact first-crossing recursion over all channel-label paths up to 24 events.
for true in (.2,.6,1.):
    p = true/(1+true)
    live = [1.]
    for m in range(1,25):
        nxt = [0.]*(m+1)
        for k,mass in enumerate(live):
            nxt[k] += mass*(1-p)
            nxt[k+1] += mass*p
        for k in range(m+1):
            interval = stream(k,m)
            if not interval or not interval[0]<=true<=interval[1]:
                # Exact uniform mixture must also reject at every exclusion.
                assert (m+1)*math.comb(m,k)*p**k*(1-p)**(m-k)<=.05+1e-12
                nxt[k] = 0.
        live = nxt
    assert .95<=sum(live)<1
