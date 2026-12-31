"""A fresh loaded solve, detached receiver and independent transmitted time trace."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from os_photonics import stack_experiment, stack_reader, stack_store as s, yee_feedback, yee_current

mini = sys.argv[1] if len(sys.argv)>1 else sys.executable
cmd = [sys.executable,"-BI","-m","os_photonics.stack_experiment"]


def unpack(x):
    a = np.array(x)
    return a[...,0]+1j*a[...,1]


with TemporaryDirectory() as tmp:
    root = Path(tmp)/"run"
    raw = subprocess.check_output(cmd+["--loaded"])
    job = json.loads(raw)
    assert job==stack_experiment.loaded_example()
    output = json.loads(subprocess.check_output(cmd+[root],input=raw))["analysis"]["results"]
    camera,bank = root/"camera",root/"bank"
    args = job["analysis"]["steps"][0]["arguments"]
    reader = [mini,"-BIS",stack_reader.__file__]
    assert output["readout"]==json.loads(subprocess.check_output(reader+["detect",camera],
        input=json.dumps(args).encode()))
    mapping = job["mapping"]
    waves = job["spec"]["wavelengths_nm"]
    amps = []
    for i,network in enumerate(mapping["networks"]):
        case = dict(job["spec"]["case"],wavelength_nm=waves[i])
        lead = {k:v for k,v in network.items() if k not in ("names","wavelength_nm")}
        ref = yee_feedback.loaded(**lead,case=case,windows=[])
        summary = s.summary(camera,line=i)
        assert summary["energy"]==ref["fields"]["energy"]
        e = summary["energy"]["loaded"]
        f = summary["terminal"]["feedback"]
        assert abs(summary["terminal_residual_J_Hz"]) < 1e-12*e["source_J_Hz"]
        band = output["loss"]["bands"][str(i)]
        scale = args["weights_Hz"][i]*output["loss"]["repetition_Hz"]
        np.testing.assert_allclose(band["terminal_source_W"],sum(band["absorbed_W"].values())+
              band["transmitted_W"]+e["vacuum_J_Hz"]*scale+band["terminal_unaccounted_W"],rtol=1e-6)
        # Independent sum of repeated round trips at the terminal planes.
        scattering = unpack(ref["scattering"])
        p = np.exp(1j*np.array([unpack(r["beta_nm_inv"])*r["length_nm"] for r in lead["segments"]]))
        direct = scattering@unpack(lead["drive_sqrt_J_Hz"])
        wave = direct
        for _ in range(50):
            wave = direct+scattering@(p*(unpack(lead["reflection"])@(p*wave)))
        out = unpack(lead["transmission"])@(p*wave)
        np.testing.assert_allclose(out,unpack(f["transmitted_sqrt_J_Hz"]),rtol=1e-12)
        amps.append((.6*out[0]-.8j*out[1])*args["weights_Hz"][i])
    freq = 299792458e9/np.array(waves)
    for gate in output["readout"]["gates"]:
        a,b = gate["gate_s"]
        t = a+(b-a)*(np.arange(16384)+.5)/16384
        q = .48*(b-a)*np.mean(abs(np.exp(-2j*np.pi*np.outer(t,freq-freq[0]))@amps)**2)
        actual = gate["contacts"]["lead"]["charge_C"]
        print("lead C",actual,q,"image difference C",gate["combined_C"])
        np.testing.assert_allclose(actual,q,rtol=1e-8)
    print("thermal",output["loss"]["power_W"],output["support"]["thermal"]["temperature_K"])
    assert all(r["matches"] for r in s.replay(bank,destination=camera,blocks=[0,5]))
    # Change the terminal without solving the material system again.
    other = root/"other"
    for network in mapping["networks"]:
        network.update(reflection=np.zeros((2,2,2)).tolist())
    with patch.object(yee_current,"_inputs",side_effect=AssertionError):
        s.register(bank,destination=other,**mapping)
        s.render(bank,destination=other)
    row = s.summary(other,line=0)
    assert row["energy"]["loaded"]==row["energy"]["matched"]
    assert row["energy"]["loaded"]!=s.summary(camera,line=0)["energy"]["loaded"]
    mapping["networks"][0]["names"].reverse()
    with np.testing.assert_raises(ValueError):
        s.register(bank,destination=root/"bad",**mapping)
