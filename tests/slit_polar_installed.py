"""Installed polar paths work without the reference generator dependencies."""
import json
from importlib import import_module
import subprocess
import sys
from os_photonics.utilities import guide


def run(module,*args,case=None):
    command = [sys.executable,"-I","-m",module,*args]
    return json.loads(subprocess.check_output(command,text=True,input=json.dumps(case)))


catalog = run("os_photonics","--python-guide")
for name in ("slit_polar","slit_polar_counts","slit_pole_ports"):
    info = guide(name)
    assert not catalog[name]["requires_node"] and name in info["markdown"]
    assert info==run("os_photonics","--python-guide",name)
    request = run("os_photonics","--python-example",name)
    assert request==info["example"]
    fn = getattr(import_module(info["module"]),info["function"])
    output = fn(**request)
    assert output==run(info["module"],case=request) and output["status"]=="bounded"
    if name=="slit_pole_ports":
        lo,hi = output["force"]["conditional_N"]
        assert 0<lo<2.9506239991809035e-22<hi
        assert output["allocations"]==192
        assert output["force"]["annular_defect"]<1e-11
        request["matched"] = False
        assert fn(**request)["status"]=="unresolved"
        continue
    if name=="slit_polar":
        lo,hi = output["conditional_N"]
        assert 0<lo<4.29361e-22<hi
        continue
    assert output["allocations"]==126 and output["spot"]["pending"]==0
    assert [item["shared"]["sign"] for item in output["predictions"]]==[
        "positive","negative","positive","positive","unresolved"]
    lo,hi = output["shared"]["conditional_N"]
    assert 0<lo<2.733878636353616e-22<hi
    # Independent order-16 radial_reference at the five transfer targets.
    truth = (1.0257845900912891e-19,-2.758738734633164e-22,2.9636095209317178e-22,
             2.55384743264254e-22,0.)
    for target,force in zip(output["predictions"],truth):
        lo,hi = target["shared"]["conditional_N"]
        assert lo<=force<=hi
    request["detector"]["matched"] = False
    assert fn(**request)["status"]=="unresolved"
    assert guide(name)["example"]["detector"]["matched"]
