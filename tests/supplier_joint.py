"""Coherent contractivity against explicit four-output Jones matrices."""
import cmath
import json
import math
import random
import subprocess
import sys

from os_photonics import supplier_phase as sp

meta = dict(specimen="synthetic",basis="unit flux sp",side="front",planes="faces",
            source="matrix",instrument="ideal",kind="synthetic")
point = dict(wavelength_nm=532,angle_deg=45)
outputs = ["R_s","R_p","T_s","T_p"]


def observe(matrix, phases=True, spread=0.):
    rows,obs = [],[]
    for j,p in enumerate("sp"):
        row = dict(point,polarization=p)
        for (q,_,out),pair in zip(outputs,matrix):
            z = pair[j]
            row[q+"_"+out] = [max(0.,abs(z)**2-spread),min(1.,abs(z)**2+spread)]
            if phases:
                obs.append(dict(point,polarization=p,output=out,quantity=q,
                                phase_rad=cmath.phase(z),error_rad=spread,extra_opl_nm=0))
        rows.append(row)
    return sp.register(spectrum=dict(meta,passive_bounds=True,resolved_outputs=True,rows=rows),
                       phase=dict(meta,time="-iwt",rows=obs))


drive = dict(s=[1,0],p=[1,0])
# Same independently acceptable columns. In phase they deliver 4 W from 2 W.
bad = [[.5,.5]]*4
for phases,state in [(True,"incompatible"),(False,"compatible")]:
    args = dict(point,table=observe(bad,phases),incident_sqrt_W=drive)
    job = dict(steps=[dict(id="test",call="supplier_phase.joint",arguments=args)])
    out = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.workflow"],
                                             input=json.dumps(job).encode()))
    r = out["results"]["test"]
    assert r["status"]==state
    if phases:
        assert "outgoing_W" not in r
    else:
        assert r["outgoing_W"]==[2.,2.] and len(r["no_phase"])==8
    print(r)
# Even arbitrary phases cannot cancel a single dominant overlap.
only = [[.9,.9],[0,0],[0,0],[0,0]]
assert sp.joint(**point,table=observe(only,False),incident_sqrt_W=drive)["status"]=="incompatible"
rng = random.Random(68)
for _ in range(40):
    # Frobenius norm below 1 guarantees a passive matrix.
    z = lambda: cmath.rect(rng.uniform(0,.34),rng.uniform(-math.pi,math.pi))
    matrix = [[z(),z()] for i in outputs]
    a,b = z(),z()
    drive = dict(s=[a.real,a.imag],p=[b.real,b.imag])
    watts = [abs(a*s+b*p)**2 for s,p in matrix]
    for phases,error in [(True,0.),(False,0.),(True,.03)]:
        result = sp.joint(**point,table=observe(matrix,phases,error),incident_sqrt_W=drive)
        assert result["status"]!="incompatible"
        for key,value in zip(("reflected_W","transmitted_W","outgoing_W"),
                             [sum(watts[:2]),sum(watts[2:]),sum(watts)]):
            lo,hi = result[key]
            assert lo-1e-14<=value<=hi+1e-14
            if phases and error==0:
                assert hi-lo<1e-14
