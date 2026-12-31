"""Real Physics Cartesian transfer with two synthetic lines and a finite aperture."""
import json
import numpy as np
from os_photonics.focus_feedback import run
from os_photonics.utilities import guide

a = guide("focus_loss")["example"]
a["glass_pupil"].update(na=.8,radial=32,azimuth=24,origin_xy_nm=[32,0])
a.update(receivers=[dict(side="front",na=.8,jones=a["jones"])],
         cells=[dict(n=[1.5,.1],center_nm=[10,0,30])],pitch_nm=30)
b = dict(a,wavelength_nm=632,glass_pupil=dict(a["glass_pupil"],power_W=.0005))
grid = dict(frame="bench",shape=[3,1,5],origin_m=[-75e-9,-25e-9,-140e-9],
            spacing_m=[50e-9]*3,k_W_mK=10,faces={"z-":dict(temperature_K=300)})
laws = [dict(dn_dK=.001),{},dict(dn_dK=.002)]
data = dict(case=[a,b],source="synthetic",grid=grid,line_laws=[laws,[{}, {},dict(heat_fraction=.5)]],
            reference_K=300,valid_K=[295,400],tolerance_K=1e-7,power_tolerance_W=1e-14)
if __name__=="__main__":
    out = run(**data)
    json.dumps(out,allow_nan=False)
    assert out["status"]=="computed",out["status"]
    last = out["history"][-1]
    heat = np.sum(last["line_heat_W"],axis=0)
    T = np.array(last["temperature_K"])
    # Independent six-neighbour stencil and bottom half-cell bath.
    t = T.reshape(5,3)-300
    u = np.pad(t,1,mode="edge")
    u[0,1:-1] = -t[0]
    q = (4*t-u[2:,1:-1]-u[:-2,1:-1]-u[1:-1,2:]-u[1:-1,:-2])*5e-7
    assert np.max(abs(q.ravel()-heat))<1e-12
    for i,o in enumerate(out["optical"]):
        deposited = sum(o["absorbed_W"])-sum(last["layer_minus_window_W"][i])
        assert abs(sum(last["line_heat_W"][i])-deposited-o["cell_absorbed_W"][0]/(1+i))<1e-17
    assert np.ptp(t[-1])>1e-4
    assert abs(last["receiver_W"][0][0]-out["history"][0]["receiver_W"][0][0])>1e-10
    print(len(out["history"]),last["heat_W"],min(T),max(T),last["receiver_W"])
    assert run(**dict(data,max_steps=1))["status"]=="thermal_unresolved"
    for line in data["case"]:
        line["glass_pupil"].update(radial=20)
    assert run(**data)["status"]=="quadrature_unresolved"
