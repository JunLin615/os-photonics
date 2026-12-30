"""Freeze the oxide pump response, then read without the solver."""
import json
import math
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from os_photonics import powercells
from oxide_refine import coating, FROZEN, SOURCE
from oxide_transfer import characteristic

table = powercells.build(SOURCE,coating(FROZEN),[[531,532],[532,533]],[[49.9,50.1]],
                         scale_range=[.999,1.001],max_intervals=32)
ray = dict(wavelength_nm=531.75,angle_deg=50,polarization="p",power_W=.001)
result = powercells.read(table,[ray])
assert result["merit_W"][1] < result["T_W"][1]+result["A_W"][1]
for scale in [.999,1,1.001]:
    r,t = characteristic(531.75,50,"p",[d*scale for d in FROZEN])
    a = math.radians(50)
    R = abs(r)**2
    T = abs(t)**2*1.52**2*math.cos(a)/math.sqrt(1.52**2-math.sin(a)**2)
    for key,x in zip(("R","T","A","merit"),(R,T,1-R-T,1-R)):
        lo,hi = result[key+"_W"]
        assert lo<=x*.001<=hi
miss = dict(ray,wavelength_nm=540)
query = dict(rays=[dict(ray,polarization="unknown"),miss],weights=dict(R=-1,T=1,A=0))
mixed = powercells.read(table,**query)
assert mixed["uncovered"]==[1] and mixed["uncovered_W"]==.001
assert mixed["merit_W"][1]-mixed["merit_W"][0]>=.002-1e-15
bounds = powercells.support(dict(R=[.4,.5],T=[.1,.4],A=[.2,.4]),dict(R=-1,T=1,A=0))
assert abs(bounds[0]+.4)<1e-12 and abs(bounds[1])<1e-12
# Finite support straddles the shared wavelength seam.
packet = dict(range_nm=[531.75,532.25],angle_range_deg=[49.95,50.05],
              polarization="unknown",power_W=.001)
assert not powercells.read(table,[packet])["gaps"]
# Both coordinate projections and all four corners are covered.
# A missing interior p patch still admits all the power in that patch.
cells = []
for state in "sp":
    box = next(c for c in table["cells"] if c["polarization"]==state)
    for i,(a,b) in enumerate([(531.75,531.9),(531.9,532.1),(532.1,532.25)]):
        for j,(u,v) in enumerate([(49.95,49.99),(49.99,50.01),(50.01,50.05)]):
            if not (state=="p" and i==j==1):
                cells.append(dict(box,range_nm=[a,b],angle_range_deg=[u,v],
                                  box={"R":[0,1],"T":[0,1],"A":[0,1]}))
sparse = dict(table,cells=cells,source="synthetic coverage test only")
failure = powercells.read(sparse,[packet])
assert failure["gaps"]==[dict(ray=0,polarization="p",range_nm=[531.9,532.1],angle_range_deg=[49.99,50.01])]
assert not powercells.read(sparse,[dict(packet,polarization="s")])["uncovered"]
line = dict(packet,angle_range_deg=[50,50])
assert powercells.read(sparse,[line])["uncovered"]==[0]
assert not powercells.read(sparse,[dict(line,range_nm=[531.9,531.9])])["gaps"]
with TemporaryDirectory() as folder:
    target = Path(folder)/"rta.json"
    target.write_text(json.dumps(table,allow_nan=False),encoding="utf8")
    raw = subprocess.check_output([sys.executable,"-I",powercells.__file__,str(target)],
                                  input=json.dumps(query),text=True)
    assert json.loads(raw)==mixed
if len(sys.argv)>1:
    with open(sys.argv[1],"x",encoding="utf8") as stream:
        json.dump(table,stream,allow_nan=False)
print(json.dumps(result))

# A single marginal fraction does not impose the same split at each line.
cells = []
packets = []
for wave,load,ts,tp in [(500,.6,.1,.9),(600,.4,.8,.2)]:
    packets.append(dict(ray,wavelength_nm=wave,power_W=load,polarization="unknown"))
    for state,value in zip("sp",(ts,tp)):
        cells.append(dict(range_nm=[wave,wave],angle_range_deg=[50,50],polarization=state,
                          box=dict(T=[value,value],R=[1-value,1-value],A=[0,0])))
ideal = dict(table,cells=cells,source="synthetic exact two-line splitter")
limits = powercells.read(ideal,packets,p_fraction=[.5,.5],weights=dict(T=1,A=0,R=0))
assert abs(limits["T_W"][0]-.22)<1e-12 and abs(limits["T_W"][1]-.78)<1e-12
for key,want in (("lower_p_W",[.1,.4]),("upper_p_W",[.5,0])):
    assert all(abs(x-y)<1e-12 for x,y in zip(limits[key],want))
free = powercells.read(ideal,packets)
assert abs(free["T_W"][0]-.14)<1e-12 and abs(free["T_W"][1]-.86)<1e-12
try:
    powercells.read(ideal,[dict(packets[0],polarization="p"),packets[1]],p_fraction=[.5,.5])
except ValueError:
    pass
else:
    raise AssertionError("ignored known p power")
print(json.dumps(limits))

# Incoherent packets, one common normalized source state. The second
# analyzer is at 45 degrees in the source's linear basis.
shared = dict(source="synthetic basis transport",p_axes=[[1,0,0],[0,1,0]])
request = dict(rays=packets,shared_stokes=shared,p_fraction=[.5,.5])
coupled = powercells.read(ideal,**request)
for k,tag in enumerate(("lower","upper")):
    q,u,v = coupled[tag+"_stokes"]
    assert abs(.6*q+.4*u)<1e-12 and abs(math.hypot(q,u,v)-1)<1e-12
    assert abs(coupled["T_W"][k]-(.5+.24*q-.12*u))<1e-12
    assert abs(coupled["T_W"][k]-(.5+(2*k-1)*.168/math.sqrt(.52)))<1e-12
    assert abs(sum(coupled[tag+"_p_W"])-.5)<1e-12
for radius in (0.,.5,1.):
    r = powercells.read(ideal,packets,shared_stokes=dict(shared,degree_max=radius))
    assert abs(r["T_W"][1]-.5-radius*math.hypot(.24,.12))<1e-12
aligned = dict(shared,p_axes=[[1,0,0],[1,0,0]])
same = powercells.read(ideal,packets,p_fraction=[.5,.5],shared_stokes=aligned)
assert max(abs(v-.5) for v in same["T_W"])<1e-12
for invalid in (shared,dict(shared,p_axes=[[0,0,0],[1,0,0]])):
    try:
        powercells.read(ideal,packets,p_fraction=[1.,1.],shared_stokes=invalid)
    except ValueError:
        pass
    else:
        raise AssertionError("impossible shared polarization")
with TemporaryDirectory() as tmp:
    target = Path(tmp)/"shared.json"
    target.write_text(json.dumps(ideal),encoding="utf8")
    raw = subprocess.check_output([sys.executable,"-I",powercells.__file__,str(target)],
                                  input=json.dumps(request),text=True)
    assert json.loads(raw)==coupled
print("Shared Stokes",coupled["T_W"])

# Independent source monitors constrain Q and V but leave U unresolved.
mq = dict(response=[.5,.5,0,0],fraction=[.8,.8])
mv = dict(response=[.5,0,0,.5],fraction=[.8,.8])
observed = dict(shared,monitors=[mq,mv])
two = powercells.read(ideal,packets,shared_stokes=observed)
for k in (0,1):
    assert abs(two["T_W"][k]-(.644+(2*k-1)*.12*math.sqrt(.28)))<1e-12
three = powercells.read(ideal,packets,shared_stokes=observed,p_fraction=[.68,.68])
assert max(abs(x-.644) for x in three["T_W"])<1e-12
circular = dict(observed,p_axes=[[0,0,1],[0,0,1]])
assert max(abs(x-.572) for x in powercells.read(
    ideal,packets,shared_stokes=circular)["T_W"])<1e-12
for bad in ([mq,dict(mq,fraction=[.1,.2])],[mq,dict(mv,fraction=[.99,1.])],
            [dict(mq,response=[.5,.6,0,0])]):
    try:
        powercells.read(ideal,packets,shared_stokes=dict(shared,monitors=bad))
    except ValueError:
        pass
    else:
        raise AssertionError("invalid or incompatible monitor")
print("Analyzer intervals",two["T_W"],three["T_W"])

# Group 0 contributes .3+.24 Q, the rest .2-.12 U. On the unit
# disk (.3-.5 f)^2 = (.24*(1-f))^2 + (.12*f)^2 at both extrema.
frac = powercells.read(ideal,packets,shared_stokes=shared,
                       transmitted_group=[0])["transmitted_share"]
for k,key in enumerate(("lower_stokes","upper_stokes")):
    q,u,v = frac[key]
    root = (.1848+(2*k-1)*math.sqrt(.1848**2-4*.178*.0324))/(2*.178)
    assert abs(root-frac["range"][k])<1e-12
    assert abs(root-(.3+.24*q)/(.5+.24*q-.12*u))<1e-12
fixed = powercells.read(ideal,[dict(packets[0],polarization="s"),packets[1]],
                        transmitted_group=[0])["transmitted_share"]
assert abs(fixed["range"][0]-.06/.38)<1e-12 and abs(fixed["range"][1]-.06/.14)<1e-12
dark = powercells.read(ideal,[miss],transmitted_group=[0])["transmitted_share"]
assert dark["range"] is None and dark["status"]=="unresolved_total"
print("Transmitted share",frac["range"])
