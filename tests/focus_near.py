"""Synthetic external host fields with and without a substrate contrast."""
from cmath import exp
from math import pi
from os_photonics import solve
pupil = dict(source="synthetic",power_W=.001,na=.85)
case = dict(task="array_patch",operation="finite",source="synthetic",periods=[1,1],
            indices=[[[1.4,.04]]],pixel_nm=30,export_models=True,wavelength_nm=532)

def run(n,points):
    support = dict(n=n,gap_nm=15,feedback_rtol=1e-11,glass_pupil=pupil,near_nm=points)
    return solve(dict(case,support=support))["result"]

for n in (1,1.5):
    result = run(n,[[0,0,0],[0,0,60],[20,0,30],[-20,0,30]])
    assert result["finite"]["beam"]==run(n,[[0,0,5]])["finite"]["beam"]
    near = result["finite"]["near"]
    assert near["status"]=="computed"
    a,b,c,d=near["rows"]
    for row in near["rows"]:
        for i,z in enumerate(row["total"]):
            assert abs(complex(*z)-sum(complex(*row[k][i]) for k in ("empty","reflected","direct")))<1e-14
    assert abs(complex(*c["total"][2])+complex(*d["total"][2]))<1e-13
    assert abs(complex(*c["total"][0])-complex(*d["total"][0]))<1e-13
    if n==1:
        assert a["reflected"]==[[0,0]]*3
        # Transverse and axial electric dipole formulas.
        p=complex(*result["substrate_moments"][0]["moment_nm3"][0])
        k=2*pi/532
        for row,r,term in [(a,30,(k*30)**2+1j*k*30-1),(c,20,2*(1-1j*k*20))]:
            assert abs(complex(*row["direct"][0])-p*exp(1j*k*r)*term/r**3)<1e-14
    else:
        assert abs(complex(*a["reflected"][0]))>1e-6
    print(n,a)

from os_photonics.cubepolar import build,focus_near
support = dict(n=1.5,gap_nm=15,feedback_rtol=1e-11,glass_pupil=pupil,near_nm=[[12,3,6]])
jones = [[.6,0],[0,.8]]
packet = build({k:v for k,v in dict(case,support=support).items() if k not in ("operation","wavelength_nm")},
               wavelengths_nm=[532])
reference = solve(dict(case,support=dict(support,polarization=jones)))["result"]["finite"]["near"]
replay = focus_near(packet,532,jones)
assert focus_near(packet,550,jones)["status"]=="outside_domain"
for key in ("empty","direct","reflected","total"):
    for a,b in zip(replay["rows"][0][key],reference["rows"][0][key]):
        assert abs(complex(*a)-complex(*b))<1e-12
