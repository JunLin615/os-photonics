"""Exercise the installed phase-cycle example without benchmark dependencies."""
import json
import subprocess
import sys
from importlib import import_module
from os_photonics.utilities import guide


def run(module,*args,request=None):
    result = subprocess.check_output([sys.executable,"-I","-m",module,*args],text=True,
                                     input=None if request is None else json.dumps(request))
    return json.loads(result)


name = "slit_counter"
catalog = run("os_photonics","--python-guide")
info = guide(name)
assert catalog[name]["requires_node"] and "slit_counter" in info["markdown"]
assert run("os_photonics","--python-guide",name)==info
request = run("os_photonics","--python-example",name)
assert request==info["example"]
module = catalog[name]["module"]
fn = getattr(import_module(module),catalog[name]["function"])
result = fn(**request)
assert run(module,request=request)==result
assert result["status"]=="bounded" and len(result["monitors"])==4
assert -3.50e-23<result["slit"]["receiver"]["conditional_N"][1]<-3.48e-23
del request["monitors"]["-1"]
assert fn(**request)["status"]=="unresolved"
assert len(guide(name)["example"]["monitors"])==4

name = "slit_pair_force"
info = guide(name)
assert catalog[name]["requires_node"] and name in info["markdown"]
assert run("os_photonics","--python-guide",name)==info
request = run("os_photonics","--python-example",name)
assert request==info["example"]
assert request["family"]==guide("slit_counter")["example"]
module = catalog[name]["module"]
fn = getattr(import_module(module),catalog[name]["function"])
out = fn(**request)
assert run(module,request=request)==out
assert out["status"]=="unresolved" and out["gap_N"]==0 and out["drive_gap"]<0
lo,hi = out["conditional_N"]
assert lo< -1.398245660855198e-22<hi<0
assert fn(**dict(request,matched=False))["status"]=="unresolved"
# Exchange the output ports at every reverse step to reverse the ratio.
for pair in request["direct"]["drive"]["reverse"]["counts"]:
    pair.reverse()
wrong = fn(**request)
assert wrong["status"]=="incompatible" and wrong["drive_gap"]>1.9
assert "conditional_N" not in wrong
predicted = fn(**request,predict_drive=True)
assert predicted["drive_gap"]==wrong["drive_gap"]
assert predicted["prediction_drive"]==wrong["direct"]["drive"]
assert predicted["family"]["monitors"]==wrong["family"]["monitors"]
assert predicted["family"]["slit"]["receiver"]["projection"]==wrong["family"]["slit"]["receiver"]["projection"]
assert predicted["family"]["slit"]["receiver"]["conditional_N"][0]>0
try:
    fn(**request,predict_drive=True,common_drive=True)
except ValueError:
    pass
else:
    raise AssertionError("conflicting drive assumptions")
