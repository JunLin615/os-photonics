"""Installed twisted taper and unresolved long wavelength with no extrapolation."""
import json
import subprocess
import sys
import numpy as np
from os_photonics import hybrid_fiber,port_receiver

cmd = [sys.executable,"-BI","-m","os_photonics.hybrid_fiber"]
case = json.loads(subprocess.check_output(cmd+["--example"]))
assert case==hybrid_fiber.example()
case["frequencies_Hz"].append("130e12")
report = json.loads(subprocess.check_output(cmd,input=json.dumps(case).encode()))
print(report["status"],[(r["status"],r["axial"]) for r in report["samples"]])
assert report["status"]=="partial" and report["solved"]==2
row = report["samples"][0]
assert row["axial"]["spectral_norm_S_change"]>0
out = port_receiver.solve(report=report,source="synthetic",channels=row["channels"],
                          reference_planes_nm=row["reference_planes_nm"],phase=report["phase"],
                          power_unit="W",lines=[dict(frequency_Hz=f,incident=[[0,0]]*4+[[1,0]]+[[0,0]]*7)
                                                for f in case["frequencies_Hz"]])
assert out["uncovered_incident_power"]==1
case.update(stations=[case["stations"][0], [1400]+case["stations"][0][1:]],
            frequencies_Hz=["194e12"],slices=[1])
straight = hybrid_fiber.solve(**case)["samples"][0]
assert straight["axial"]["spectral_norm_S_change"]<1e-10
np.testing.assert_allclose(np.array(straight["S"])[:6,:6],0,atol=1e-10,rtol=0)
