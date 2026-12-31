"""Compare the disk quadrature with azimuthally integrated dyadic Fresnel coefficients."""
from pathlib import Path
from runpy import run_path
import json
import numpy as np
from os_photonics import order_process as process

data = run_path(str(Path(__file__).with_name("order_band.py")))
receiver = dict(axis=[0,0,1],half_angle_deg=5,
                lines=[dict(wavelength_nm=600,angle_deg=0,power_W=.001,jones=[[0,0],[1,0]])])
power = dict(source="glass Fresnel",kind="analytic",scenario="nominal",receiver=receiver,
             observed_W=.001*.96,tolerance_W=1e-10)
report = process.solve(model=data["model"],designs=dict(glass=data["geometry"]),
                       scenarios=dict(nominal=[{}]),min_width_nm=10,min_depth_nm=20,
                       requirements=[dict(receiver=receiver,lower_W=.0009,upper_W=.001)],
                       holdouts=[power])
sensor = data["inputs"]()
sensor["lines"].pop()
cfg = dict(edges_K=[1,1.5,1.8],radial=2,sectors=4)
nodes = process.disk(**cfg)
assert np.isclose(sum(row["weight_K2"] for row in nodes),np.pi*1.8**2)
k = 2*np.pi/600
n = np.array([1.,1.5])
eps = (1.7+.15j)**2
inv = (eps+2*n*n)/(3*n*n*(k*40)**3*(eps-n*n))
matrix = np.diag(inv-1j*n/(6*np.pi))
for a,b in zip([0,1,1.5],cfg["edges_K"]):
    for fraction in (.25,.75):
        q = np.sqrt(n*n-a*a-fraction*(b*b-a*a)+0j)
        phase = np.exp(1j*k*np.array([70,110])*q)
        # Azimuth averages of transverse projections onto y, TE and TM respectively.
        for adm,proj in [(q,.5*np.ones(2)),(n*n/q,.5*(q/n)**2)]:
            r = (adm-adm[::-1])/sum(adm)
            green = np.array([[r[0],1+r[1]],[1+r[0],r[1]]])*(proj/q)*np.outer(phase,phase)
            matrix -= 1j*(b*b-a*a)/(16*np.pi)*green
base = [np.exp(-1j*k*70)-.2*np.exp(1j*k*70),.8*np.exp(1j*k*1.5*110)]
moment = np.linalg.solve(matrix,2j*np.array(base))
front,rear = -inv.imag*abs(moment)**2/(2*376.730313*(k*1e9)**2)
expected = float(.35*front-.4*rear-1e-20)
holdout = dict(source="TE/TM azimuth integral",kind="independent_numerical",scenario="nominal",
               reading="difference_A",observed_A=expected,tolerance_A=1e-29)
job = dict(detector=sensor,grid=data["grid"],quadrature=dict(disk=dict(cfg,tolerance_A=1e-18)),
           required=dict(sum_A=[0,2e-18]),holdouts=[holdout])
out = process.arrays(report,**job)
json.dumps(out,allow_nan=False)
design = out["designs"]["glass"]
r = design["scenarios"]["nominal"]["readout"]
print(r["status"],expected,r["readings"],r["shifts_A"])
assert r["status"]=="within_tolerance"
np.testing.assert_allclose(r["readings"]["difference_A"],expected,atol=0,rtol=1e-10)
assert design["system"]=="pass" and design["current"]=="unresolved"
assert set(r["shifts_A"])=={"radial","azimuth","cutoff"}
assert process._compare(r,r["probes"],0)["status"]=="unresolved"
for face,index in zip(("front","rear"),(1.,1.5)):
    coverage = r["coverage"][0][face]
    assert coverage["nodes"]==24
    assert np.isclose(coverage["propagating_K2"],np.pi*index**2)
    assert np.isclose(coverage["evanescent_K2"],np.pi*(1.8**2-index**2))
