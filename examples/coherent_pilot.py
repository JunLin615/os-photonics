"""Synthetic blank and sample with an indistinguishable transfer drift."""
import cmath
from copy import deepcopy
import json
import math
import subprocess
import sys

from os_photonics import solve
from os_photonics.coherent_pilot import infer


def experiment():
    q = {"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,32],"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[2,1,1],"n":[1.7,0.03]}],"feedback_rtol":1e-10,"glass_pupil":{"na":1.4,"inner_na":0.8,"source":"synthetic","power_W":0.001,"origin_xy_nm":[9,15]},"collection":{"na":1.4,"inner_na":0.8,"analyzer":[1,0,0],"receive":{"source":"synthetic","origin_xy_nm":[9,15],"phase_rad":[0,1.57],"reference_sqrt_W":[0.0001,0]}}}
    port = solve(q)["result"]["beam"]["receive"]
    assert port["status"]=="computed"
    E,S = [complex(*port[k]) for k in ("empty_sqrt_W","signal_sqrt_W")]
    P = .006+.001j
    drift = 1.003*cmath.exp(.007j)

    def frames(a,start):
        rows = []
        for j in range(4):
            t = j*math.pi/2
            b = 1e-4*cmath.exp(1j*t)
            rows.append(dict(window_s=[start+j,start+j+.5],phase_rad=t,phase_error_rad=1e-6,
                             plus_W=abs(a+b)**2/2,minus_W=abs(a-b)**2/2,
                             error_W=5e-12,saturated=False))
        return dict(stationary=True,cross_limit_W=1e-6,frames=rows)

    case = dict(source="synthetic annular microscope",clock="common exposure origin",
                shared_transfer=True,pilot_change_radius=0,
                blank=dict(science=frames(E,0),pilot=frames(P,0)),
                sample=dict(science=frames(S*drift,5),pilot=frames(P*drift,5)))
    alternate = deepcopy(case)
    # Unchanged sample and different common transfer. All science
    # exposures remain identical, even the separate plus/minus powers.
    other = drift*S/E
    assert abs(other*E-S*drift)<1e-16
    alternate["sample"]["pilot"] = frames(P*other,5)
    return case,alternate,S/E-1


if __name__=="__main__":
    case,alternate,truth = experiment()
    result = json.loads(subprocess.check_output(
        [sys.executable,"-m","os_photonics.coherent_pilot"],input=json.dumps(case),text=True))
    assert abs(complex(*result["contrast"])-truth)<=result["radius"]
    assert result["change_resolved"] and result["relative_power_change"][1]<0
    null = infer(**alternate)
    assert null["status"]=="bounded" and not null["change_resolved"]
    uncertain = infer(**dict(case,pilot_change_radius=.004))
    assert not uncertain["change_resolved"]
    print(json.dumps(dict(request=case,result=result,null=null,drift_bound=uncertain["amplitude"])))
    assert infer(**dict(case,shared_transfer=False))["status"]=="unresolved"
    for key,value,reason in [("window_s",[5.1,5.6],"different_windows"),
                             ("saturated",True,"saturation")]:
        data = deepcopy(case)
        data["sample"]["pilot"]["frames"][0][key] = value
        assert infer(**data)["reason"]==reason
