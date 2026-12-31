"""Check overlapping gate covariance by linear relations and separated tails by decay."""
from pathlib import Path
import runpy

import numpy as np
from os_photonics.focus_volume import detect

sample = runpy.run_path(str(Path(__file__).with_name("focus_noise.py")))
spec,result,dual = (sample[k] for k in ("spec","result","dual"))
windows = [[1e-6,4e-6],[0,1e-6],[0,4e-6],[1.5e-6,2e-6]]
out = detect(result,**dict(spec,gates_s=windows),electronics=dict(dual,cross_gate_noise=True))
joint = np.array(out["joint_noise"]["covariance"])
sd = np.sqrt(np.diag(joint))
corr = joint/np.outer(sd,sd)
assert np.linalg.eigvalsh(corr)[0]>-1e-11
for i,row in enumerate(out["gates"]):
    np.testing.assert_allclose(joint[4*i:4*i+4,4*i:4*i+4],row["noise"]["covariance"],rtol=1e-10)
# Entire gate charge and duration-weighted mixer outputs are additive.
for j in range(4):
    first,second = [(1,0),(1,1),(.75,.25),(.75,.25)][j]
    np.testing.assert_allclose(joint[8+j],first*joint[j]+second*joint[4+j],rtol=1e-9)
# The current a microsecond later retains only a decayed copy of the random initial state.
expected = 0
for arm,rate in zip(out["gates"][1]["arms"],[.5,1.4]):
    noise = arm["noise"]
    expected += (noise["shot"][0][0]+noise["white"][0][0])*np.exp(-2*np.pi*rate)
np.testing.assert_allclose(joint[4,12],expected,atol=0,rtol=1e-10)
print(corr[4,12],corr[1,5])
