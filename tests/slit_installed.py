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
