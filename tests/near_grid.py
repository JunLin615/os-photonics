"""Held exterior coefficients and a fresh multi-point complex-field comparison."""
from itertools import product
import json
from os_photonics import order_near as near, order_bank
from os_photonics.utilities import guide

job = guide("order_bank")["example"]
base = job["nodes"][0]
def bank(points):
    nodes = [dict(base,wavelength_nm=w,angle_deg=a,azimuth_deg=z) for w,a,z in points]
    return order_bank.solve(**dict(job,nodes=nodes,exterior_fields=True))

axes = ([600,610],[18,20],[30,32])
options = dict(knots_nm=axes[0],angles_deg=axes[1],azimuths_deg=axes[2],
               max_step_nm=10,max_step_deg=2,max_step_azimuth_deg=2,tolerance=.003)
data = bank([*product(*axes),(605,19,31)])
table = json.loads(json.dumps(near.reduce_grid(data,tolerance_xy=.01,**options)))
print(table["cells"])
assert table["status"]=="tested"
query = dict(wavelength_nm=607,angle_deg=18.4,azimuth_deg=31.7,side="T",
             ps_V_m=[[3,0],[0,4]],points_nm=[[0,0,0],[33,80,50],[400,10,300]],
             tolerance_V_m=1,tolerance_A_m=.01)
fresh = bank([(607,18.4,31.7)])
for side in ("T","R"):
    query.update(side=side)
    got = near.read_grid(table,**query)
    actual = near.read(fresh,**query)
    assert got["method"]=="interpolated"
    for name,tol in (("E_V_m",.03),("H_A_m",.0001)):
        err = max(abs(complex(*a)-complex(*b)) for x,y in zip(got["samples"],actual["samples"])
                  for a,b in zip(x[name],y[name]))
        print(side,name,err)
        assert err<tol
assert near.read_grid(table,**dict(query,wavelength_nm=620))["status"]=="outside"
assert near.read_grid(table,**dict(query,tolerance_V_m=0))["status"]=="unresolved"
strict = near.reduce_grid(data,tolerance_xy=0,**options)
assert near.read_grid(strict,**query)["samples"]==[]
exact = dict(query,wavelength_nm=600,angle_deg=18,azimuth_deg=30)
assert near.read_grid(strict,**exact)["samples"]==near.read(data,**exact)["samples"]

beam = {k:query[k] for k in ("ps_V_m","angle_deg","azimuth_deg")}
args = dict(wavelength_nm=607,side="R",samples_per_axis=3,tolerance_V_m=1,
            tolerance_A_m=.01,tolerance_W=1e-16,
            pixels=[dict(center_nm=[100,20,15],size_nm=[90,70])])
single = near.receive(table,beams=[beam],**args)
double = near.receive(table,beams=[beam,beam],**args)
print(single["pixels"])
assert single["status"]=="within_tolerance"
assert double["pixels"][0]["signed_W"]==4*single["pixels"][0]["signed_W"]
off = dict(beam,ps_V_m=[[-3,0],[0,-4]])
assert near.receive(table,beams=[beam,off],**args)["pixels"][0]["signed_W"]==0
assert near.receive(strict,beams=[beam],**args)["pixels"] is None
assert near.receive(table,beams=[beam],**dict(args,tolerance_W=0))["status"]=="unresolved"
# One period at fine sampling integrates all off-diagonal terms to zero.
from math import cos, radians, isclose
for side in ("T","R"):
    got = near.receive(table,beams=[dict(beam,angle_deg=18,azimuth_deg=30)],
        **dict(args,side=side,wavelength_nm=600,samples_per_axis=4,
               pixels=[dict(center_nm=[0,0,5],size_nm=[500,435])]))
    power = sum(abs(sum(complex(*a)*complex(*b) for a,b in zip(r,beam["ps_V_m"])))**2
                for o in data["nodes"][0]["orders"] if o["side"]==side for r in o["jones"])
    expected = power*cos(radians(18))/(2*376.730313)*500*435*1e-18
    assert isclose(got["pixels"][0]["signed_W"],expected,rel_tol=1e-12)

# Single dipole in the prescribed near field, both choices of outward axis.
import numpy as np
pitch = 32
site = dict(center_nm=[57,43,60],n=[1.6,.08])
cluster = dict(wavelength_nm=607,beams=[beam],cells=[site],pitch_nm=pitch,
               points_nm=[[57,43,0],[57,43,120]],tolerance_V_m=1,
               tolerance_A_m=.01,tolerance_W=1e-16)
for side in ("R","T"):
    out = near.scatter(table,side=side,**cluster)
    print(side,out["cell_absorbed_W"],out["radiated_host_W"],out["balance_error_W"])
    assert out["status"]=="within_tolerance"
    incident = near.read_grid(table,**dict(query,side=side,points_nm=[site["center_nm"]]))
    field = np.array([complex(*z) for z in incident["samples"][0]["E_V_m"]])
    n = table["knots"][0]["input"].get("incident_n" if side=="R" else "substrate_n",1)
    k = 2*np.pi/(607e-9)
    eps = complex(*site["n"])**2
    alpha = 3*n*n*(pitch*1e-9)**3*(eps-n*n)/(eps+2*n*n)
    alpha /= 1-1j*k**3*n*alpha/(6*np.pi)
    expected = k*alpha.imag*np.linalg.norm(field)**2/(2*376.730313)
    assert isclose(out["extracted_W"],expected,rel_tol=1e-13)
    assert abs(out["balance_error_W"])<1e-30
    # At opposite points E is even, H is odd. Check the +z direction explicitly.
    a,b = out["samples"]
    vec = lambda row,key: np.array([complex(*z) for z in row[key]])
    assert np.array_equal(vec(a,"scattered_E_V_m"),vec(b,"scattered_E_V_m"))
    assert np.array_equal(vec(a,"scattered_H_A_m"),-vec(b,"scattered_H_A_m"))
    t = k*n*60e-9
    expected = (k**3*n**2*alpha*np.exp(1j*t)*(1+1j/t)/(4*np.pi*t*376.730313)
                *np.cross([0,0,1],field))
    assert np.max(abs(vec(a if side=="R" else b,"scattered_H_A_m")-expected))<1e-15
    sites = [site,dict(site,center_nm=[100,20,75])]
    def pair(beams):
        return near.scatter(table,side=side,**dict(cluster,beams=beams,cells=sites))
    one,two,dark = pair([beam]),pair([beam,beam]),pair([beam,off])
    assert abs(one["balance_error_W"])<1e-30
    assert one["cell_absorbed_W"][0]!=out["cell_absorbed_W"][0]
    assert two["cell_absorbed_W"]==[4*x for x in one["cell_absorbed_W"]]
    assert dark["cell_absorbed_W"]==[0,0]
    assert near.scatter(strict,side=side,**cluster)["cell_absorbed_W"] is None
    assert near.scatter(table,side=side,**dict(cluster,tolerance_W=0))["status"]=="unresolved"
    json.dumps(out,allow_nan=False)

# Closed-surface integration of the scattered field around the interacting pair.
u,w = np.polynomial.legendre.leggauss(10)
center = np.array([80,33,667])
radius = 500
sites = [dict(site,center_nm=[57,43,660]),dict(site,center_nm=[100,20,675])]
points = [(center+radius*np.array([np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z])).tolist()
          for z in u for phi in np.arange(20)*np.pi/10]
packet = near.scatter(table,side="T",**dict(cluster,points_nm=points,cells=sites))
power = 0
for weight,row,point in zip(np.repeat(w,20),packet["samples"],points):
    flux = .5*np.cross(vec(row,"scattered_E_V_m"),vec(row,"scattered_H_A_m").conj()).real
    power += weight*flux@((point-center)/radius)*np.pi/10*(radius*1e-9)**2
print(power/packet["radiated_host_W"]-1)
assert isclose(power,packet["radiated_host_W"],rel_tol=1e-10)

# Nonuniform grating, two dipoles, propagating return quadrature.
pupil = [dict(angle_deg=a,azimuth_deg=b,weight_sr=.0001) for a,b in product(*axes[1:])]
def returned(beams):
    return near.scatter(table,side="R",return_pupil=pupil,include_incident=True,
                        **dict(cluster,cells=sites,beams=beams))
lit,dark = returned([beam]),returned([beam,off])
assert lit["status"]=="within_tolerance" and lit["return_work_W"]!=0
assert dark["cell_absorbed_W"]==[0,0]
assert abs(lit["balance_error_W"])<1e-30
print(lit["cell_absorbed_W"],lit["return_work_W"])
