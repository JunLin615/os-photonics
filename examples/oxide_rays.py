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
