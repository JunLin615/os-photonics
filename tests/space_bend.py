"""Synthetic miter phase, reciprocal return, and actual PEC vector fields."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import solve, space_bend as sb


def mode(x,y):
    def field(n,m,value):
        return [[[value,0]]*m]*n
    return dict(n_eff=1, beta_rad_m=2*np.pi*1e6,
                fields=dict(Ex_V_m=field(2,1,x), Ey_V_m=field(1,2,y), Ez_V_m=field(2,2,0),
                            Hx_A_m=field(1,2,-y/sb.Z0), Hy_A_m=field(2,1,x/sb.Z0),
                            Hz_A_m=field(1,1,0)))


def unpack(pairs):
    p = np.asarray(pairs)
    return p[...,0]+1j*p[...,1]


box = dict(nx=1,ny=1,spacing_nm=1000,wavelength_nm=1000,modes=[mode(0,1)])
ident = np.eye(3)
case = dict(left=box,right=box,left_axes=ident,right_axes=[[0,0,1],[0,1,0],[-1,0,0]],
            keep=1,pitch_nm=100,shape=[4,2],incident=[[1,0],[0,0]])
res = sb.solve(**case)
# Finite sum over four equally spaced tilted plane wave samples.
phase = np.sqrt(2)*np.pi*.1
t = np.sin(4*phase)/(4*np.sin(phase))
np.testing.assert_allclose(unpack(res["outgoing"]), [0,t],atol=1e-14)
np.testing.assert_allclose(res["unmatched_W"],1-t*t)
# Right basis rotated. A single loaded auxiliary channel reflects into the drive.
other = dict(box,modes=[mode(.6,.8),mode(.8,-.6)])
loaded = dict(case,right_axes=ident,right=other,returns=[[0,.5]])
res = sb.solve(**loaded)
np.testing.assert_allclose(unpack(res["outgoing"]), [.18j,.8],atol=1e-14)
np.testing.assert_allclose(res["omitted_W"],.27)
np.testing.assert_allclose(res["unmatched_W"],.36*.25*.64)
# A constant-amplitude finite receiver over four equidistant sites.
spot = dict(waist_nm=[250,250],center_nm=[0,0],polarization=[[1,0],[0,0]])
res = sb.solve(**dict(case,shape=[2,2],right_axes=ident,
                      right=dict(box,modes=other["modes"][:1]),right_spots=[spot]))
np.testing.assert_allclose(res["spot_W"],.36)
assert res["omitted_W"] == 0
# Actual bundled staggered fields, including longitudinal components.
pec = solve(dict(task="vectorchannel",wavelength_nm=1550,index_grid=[[1.5]*5]*4,
                 spacing_nm=250,count=3))["result"]
assert len(pec["modes"]) == 3
corner = dict(pitch_nm=50,shape=[32,28],right_spots=[dict(spot,center_nm=[180,120])])
path = dict(boxes=[pec,pec],modes=["TE10"],corners=[corner],up=[0,1,0],
            points_nm=[[0,0,0],[0,0,1000],[0,0,2100]],incident=case["incident"])
report = sb.path(**path)
beta = np.sqrt((2*np.pi*1.5/1550)**2-(2*np.sin(np.pi/10)/250)**2)
np.testing.assert_allclose(unpack(report["outgoing"]),[0,np.exp(2100j*beta)], atol=1e-8)
path["points_nm"][-1] = [350,250,2100]
path["incident"] = [[1,0],[0,.3]]
path["corners"][0]["returns"] = [[0,.3]]*5
report = json.loads(subprocess.check_output([sys.executable,"-I","-m","os_photonics.space_bend"],
                                           input=json.dumps(path).encode()))
bend = report["bends"][0]
s = unpack(report["samples"][0]["S"])
np.testing.assert_allclose(s,s.T,atol=1e-14)
assert np.linalg.norm(s,2) <= 1
powers = [bend[key] for key in ("omitted_W","spot_W","unmatched_W")]
assert min(powers)>0
np.testing.assert_allclose(sum(powers),report["blocks"][1]["deficit_W"])
print(t, powers, report["outgoing"])
