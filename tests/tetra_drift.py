"""Two-reservoir advection and independent branch charge and heat ledgers."""
from math import fsum, isclose
from tempfile import TemporaryDirectory
from pathlib import Path

from os_photonics import tetra_transport, tetra_clock, tetra_clock_reader

mesh = dict(vertices_nm=[[0,0,0],[1000,0,0],[0,1000,0],[0,0,1000],[0,0,-2000]],
            tetrahedra=[[0,1,2,3],[0,1,2,4]], regions=["a","b"],
            boundaries=dict(tap=[[0,1,3]], wall=[[1,2,3],[0,2,3],[0,1,4],[0,2,4],[1,2,4]]))
# 1 um/ns downward through 0.5 um² with 1/6 um³ donor volume gives 3/ns.
drift = dict(field_V_m=[[0,0,-1e5]]*2,mobility_m2_Vs=[.01]*2,sign=1)
args = dict(mesh=mesh, previous_C=[1e-15,0], generated_A=[0,0], dt_s=1e-9,
            diffusivity_m2_s=[0,0], contacts_m_s={}, recombination_s=None)
for sign,target in [(1,.75e-15),(-1,0)]:
    r = tetra_transport.step(**args,drift=dict(drift,sign=sign))
    assert isclose(r["carrier_C"][1],target,rel_tol=1e-13)
    assert isclose(r["drift_out_A"][0],target/args["dt_s"],rel_tol=1e-13)
    assert fsum(r["drift_out_A"])==0 and abs(r["charge_residual_C"])<1e-29

job = tetra_clock.example()
R = dict(zmax=2e6,zmin=1e6)
C = dict(zmax=2e-15,zmin=5e-15)
job["network"]["detector"].update(collection_s=None,resistance_ohm=R,load_cell=dict(zmax=0,zmin=3))
job.update(capacitance_F=C,transport=dict(diffusivity_m2_s=[2e-6]*48,contacts_m_s=dict(zmax=40,zmin=5),
    drift=dict(field_V_m=[[0,0,1e4]]*48,mobility_m2_Vs=[.001]*48,sign=-1)))
with TemporaryDirectory() as tmp:
    path = Path(tmp)/"clock"
    tetra_clock.solve(**job,filename=path,stop_at=2)
    final = tetra_clock.solve(**job,filename=path,resume=True)
    assert final==tetra_clock.simulate(**job) and final["status"]=="completed"
    previous = dict.fromkeys(R,0.)
    for step in range(1,5):
        row = tetra_clock_reader.read(path,step=step,cells=range(48))
        s = row["summary"]
        dt = s["end_s"]-s["start_s"]
        assert abs(fsum(x["drift_out_A"] for x in row["cells"]))<1e-22
        assert abs(s["system_residual_J"])<1e-27
        for name,b in s["branches"].items():
            v,v0 = b["voltage_V"],previous[name]
            amps = s["contacts_A"][name]
            assert isclose(amps,C[name]*(v-v0)/dt+v/R[name],rel_tol=1e-12)
            assert isclose(amps*v*dt,b["load_W"]*dt+b["implicit_loss_J"]+
                           .5*C[name]*(v*v-v0*v0),rel_tol=1e-12)
            previous[name] = v
        print(step,s["voltage_V"],s["contacts_A"],s["system_residual_J"])
