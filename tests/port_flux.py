"""Independent face integral for overlapping fields and mismatched impedances."""
import json
import subprocess
import sys
from copy import deepcopy
import numpy as np
from os_photonics import port_metric


def pairs(a):
    return np.stack((a.real, a.imag), axis=-1).tolist()


def face(labels, electric):
    e = np.asarray(electric, dtype=complex)
    h = np.stack((-e[...,1], e[...,0]),axis=-1)/300
    return dict(channels=labels, area_m2=[1e-12,3e-12],
                incident=pairs(np.concatenate((e,-h),axis=-1)),
                outgoing=pairs(np.concatenate((e,h),axis=-1)))


left = face(["b","a"],[[[1,1j],[.2,0]], [[.3j,.5],[1,1j]]])
right = face(["c"],[[[1,0],[.5j,0]]])
s = np.array([[0,0,.2],[0,.1,0],[.3,.1j,0]])
row = dict(frequency_Hz="193e12",S=pairs(s),faces=[left,right])
request = dict(samples=[row], channels=["a","b","c"], source="synthetic planar fields",
               phase="exp(-iwt)", reference_planes_nm=[0,0,500], power_unit="W",
               max_condition=100, gain_tolerance=1e-10, cross_tolerance=1e-12)
report = json.loads(subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.port_metric",
                                             "--fields"], text=True, input=json.dumps(request)))
a = np.array([1e6, .5e6j, .3e6])
result = port_metric.apply(report=report, lines=[dict(frequency_Hz="193e12",incident=pairs(a))])


def watts(amplitudes, direction):
    total = 0.
    for f,indices in [(left,[1,0]),(right,[2])]:
        for j,area in enumerate(f["area_m2"]):
            ex,ey,hx,hy = sum(amplitudes[k]*np.array([complex(*z) for z in v[j]])
                              for k,v in zip(indices,f[direction]))
            total += area*(ex*hy.conjugate()-ey*hx.conjugate()).real/2
    return total


np.testing.assert_allclose(result["incident_power"], -watts(a,"incident"))
np.testing.assert_allclose(sum(result["output_power"]), watts(s@a,"outgoing"))
print(result["incident_power"],sum(result["output_power"]))
bad = deepcopy(row)
bad["frequency_Hz"] = "194e12"
bad["faces"][1]["outgoing"][0][0][3][0] *= 3
partial = port_metric.from_fields(**dict(request,samples=[row,bad]))
loss = partial["samples"][1]
print(loss["relative_cross_bound"])
assert partial["status"]=="partial" and loss["status"]=="coupled_flux"
assert loss["S"] is None and "passive" not in loss
with np.testing.assert_raises(ValueError):
    port_metric.from_fields(**dict(request,reference_planes_nm=[0,5,500]))
# The third mode has intensity weights 1 and 3/4, with the first
# outgoing H tripled. C times the common scale is (3-1)/2.
np.testing.assert_allclose(loss["relative_cross_bound"],1/np.sqrt(1.75*3.75))

# The full signed basis retains cross flux even for the rejected sample.
signed_request = {k:v for k,v in request.items() if k!="cross_tolerance"}
signed = port_metric.signed(**dict(signed_request,samples=[bad]))
line = dict(frequency_Hz="194e12",incident=pairs(a))
result = port_metric.apply(report=signed,lines=[line])
net = 0.
for f,indices in zip(bad["faces"],[[1,0],[2]]):
    for j,area in enumerate(f["area_m2"]):
        ex,ey,hx,hy = sum(amps[k]*np.array([complex(*z) for z in v[j]])
            for name,amps in (("incident",a),("outgoing",s@a))
            for k,v in zip(indices,f[name]))
        net += area*(ex*hy.conjugate()-ey*hx.conjugate()).real/2
print(net,result["incident_power"],result["output_power"])
np.testing.assert_allclose(sum(result["output_power"])-result["incident_power"],net,rtol=1e-12)
np.testing.assert_allclose(result["lines"][0]["native_outgoing"],pairs(s@a))
null = deepcopy(bad)
null["faces"][1]["outgoing"] = np.zeros((1,2,4,2)).tolist()
assert port_metric.signed(**dict(signed_request,samples=[null]))["status"]=="unresolved"
