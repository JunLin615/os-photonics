"""Continuous two-channel anchor, shared across a 1 Hz beat."""
import json,subprocess,sys
from math import pi
import numpy as np
from os_photonics import port_receiver

meta = dict(channels=["a","b"],reference_planes_nm=[0,0],power_unit="W")
samples = [dict(**meta,status="solved",frequency_Hz=str(10**15+i),passive=True,
                S=[[[.5,0],[0,0]],[[0,0],[.5,0]]]) for i in range(2)]
report = dict(samples=samples,uncovered=[],basis="orthogonal_power_waves",phase="exp(-iwt)",power_unit="W")
anchor = dict(source="synthetic",range_rad=[-pi/3,pi/4],incident=[0,1],outgoing=[0,0],parts=4)
job = dict(report=dict(scenarios=[dict(id="a",weight=1,report=report)]),**meta,
           source="synthetic",phase="exp(-iwt)",windows_s=[[0,.25],[.25,.5]],analyzer=[[.5,0],[.5,0]],
           lines=[dict(frequency_Hz=s["frequency_Hz"],incident=[[1,0],[1,0]]) for s in samples],
           anchor_phase=anchor)
r = json.loads(subprocess.check_output([sys.executable,"-IS",port_receiver.__file__,"--gates"],
                                      input=json.dumps(job).encode()))
nominal = .25*(2+np.array([1,-1])*4/pi)
print(r["phase_bounds_W"])
np.testing.assert_allclose(r["mean_W"],nominal)
np.testing.assert_allclose(r["phase_bounds_W"],nominal[:,None]*[.75,1])
anchor["outgoing"] = [0,1]
fixed = port_receiver.gates(**job)
np.testing.assert_allclose(fixed["phase_bounds_W"],nominal[:,None]*[1,1])
