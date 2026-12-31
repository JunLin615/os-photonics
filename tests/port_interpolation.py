"""Passive complex interpolation, sinusoidal delay and a real modal cutoff."""
import cmath
import json
import subprocess
import sys
from os_photonics import path_ports,port_receiver
from os_photonics.utilities import guide

params = guide("path_ports")["example"]
report = path_ports.solve(**dict(params,frequencies_Hz=["135e12","193e12","193.5e12","194e12"]))
channels = params["channels"]
def line(f):
    return dict(frequency_Hz=f,incident=[[.5,.5],[0,2]])
request = dict(source="synthetic TE01",channels=channels,reference_planes_nm=[0,10000],
               power_unit="W",phase="exp(-iwt)",lines=[line("193.6e12")],report=report,
               knots_Hz=["135e12","193e12","194e12"],tolerance=.1,max_step_Hz="60e12")
def read(**kw):
    return port_receiver.interpolate(**dict(request,**kw))
result = json.loads(subprocess.check_output([sys.executable,"-IS",port_receiver.__file__,"--interpolate"],
                    input=json.dumps(request),text=True))
print(result["segments"])
assert result["lines"][0]["method"]=="interpolated"
wide = path_ports.solve(**dict(params,frequencies_Hz=["193e12","194e12","195e12"]))
assert read(report=wide,knots_Hz=["193e12","195e12"])["status"]=="uncovered"
assert read(tolerance=0)["status"]=="uncovered"
assert read(lines=[line("150e12")])["status"]=="uncovered"
assert read(lines=[line("193e12"),line("196e12")])["status"]=="partial"
assert read(lines=[line("193.5e12")],tolerance=0)["lines"][0]["method"]=="recorded"
assert read(knots_Hz=["193e12","193.5e12"])["status"]=="uncovered"
# Replace with a matched ideal delay. Frobenius curvature = sqrt(2) times per-entry curvature.
omega = 3e-13
for row in report["samples"]:
    if row["status"]!="solved":
        continue
    z = cmath.exp(1j*omega*float(row["frequency_Hz"]))
    off = [z.real,z.imag]
    row["S"] = [[[0,0],off],[off,[0,0]]]
r = read(curvature_per_Hz2=2**.5*omega**2,lines=[line("193.1e12"),line("193.8e12")])
print(r["output_power"],r["conditional_output_ranges"])
for p,(lo,hi) in zip([8,1],r["conditional_output_ranges"]):
    assert lo<p<hi
assert read(curvature_per_Hz2=0)["status"]=="uncovered"
assert read(max_step_Hz="5e11")["status"]=="uncovered"

# Common scattering phase, equal-norm coherent superpositions at two alternative ports.
a = 2**-.5
axes = dict(dark=[[a,0],[0,a]],bright=[[a,0],[0,-a]])
lines = [dict(frequency_Hz=f,incident=[[1,0],[0,1]]) for f in ("193e12","193.2e12")]
errors = [dict(frequency_Hz=r["frequency_Hz"],source="synthetic norm",frobenius=e)
          for r,e in zip(sorted((q for q in report["samples"] if q["status"]=="solved"),key=lambda row:float(row["frequency_Hz"])),[.002,.003,.004])]
r = read(analyzers=axes,lines=lines,sample_errors=errors,curvature_per_Hz2=2**.5*omega**2)
assert abs(r["lines"][1]["sample_error"]-.0024)<1e-15
dark,bright = [r["analyzers"][k] for k in axes]
print(dark["conditional_range"],bright["conditional_range"])
assert dark["power"]==0 and dark["conditional_range"][1]>0
assert bright["conditional_range"][0]<4<bright["conditional_range"][1]
assert read(analyzers=axes,lines=lines+[line("150e12")])["analyzers"]["bright"]["power"] is None
assert read(tolerance=.02)["status"]=="computed"
assert read(sample_errors=errors,tolerance=.02)["status"]=="uncovered"
try:
    read(sample_errors=errors[:-1])
except ValueError:
    pass
else:
    raise AssertionError("missing error record")
