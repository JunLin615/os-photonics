"""Run from outside the checkout after installing the package."""
import json
import subprocess
import sys
from pathlib import Path

from os_photonics import solve

case = dict(task="film", wavelength_nm=532, angle_deg=45, substrate_n=1.5,
            layers=[dict(n=[2, 0.3], thickness_nm=80)])
batch = [dict(case, polarization=p) for p in ("s", "p")]
results = solve(batch)
cli = subprocess.check_output([sys.executable, "-m", "os_photonics"],
                              input=json.dumps(batch), text=True)
assert json.loads(cli) == results
for item, expected in zip(results, (0.31144624854166164, 0.4093049160821809)):
    assert abs(item["result"]["A"] - expected) < 1e-12

from os_photonics import session

with session() as run:
    assert run(batch) == results
    for bad in ({"task":"unknown"}, dict(batch[0], wavelength_nm=float("nan"))):
        try:
            run(bad)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid session request")
        assert run(batch[0]) == results[0]
    # Bisection on the falling flank of a transparent etalon.
    lo, hi = 0., 75.
    for _ in range(28):
        d = (lo+hi)/2
        r = run(dict(task="film",wavelength_nm=600,polarization="s",substrate_n=1,
                     layers=[dict(n=2,thickness_nm=d)]))["result"]
        if r["T"] > 32/41:
            lo = d
        else:
            hi = d
    assert abs(d-37.5) < 1e-6
try:
    run(batch)
except RuntimeError:
    pass
else:
    raise AssertionError("used a closed worker")

additional = [
    dict(task="waves", wavelength_nm=500, dx_nm=200, dy_nm=200, z_nm=125,
         field=[[[1, 0]]]),
    dict(task="modes", wavelength_nm=1000, n_core=2, n_clad=1.45,
         thickness_nm=500, polarization="TE", x_nm=[-250, 0, 250]),
    dict(task="grating", wavelength_nm=532, period_nm=800, thickness_nm=180,
         fill=0.5, ridge_n=1.8, groove_n=1, substrate_n=1.5),
    dict(task="beam", source="synthetic", stack={"substrate_n": 1.5},
         rays=[dict(wavelength_nm=532, angle_deg=0, polarization="p",
                    band="pump", point_m=[0, 0, 0], power_W=1)]),
]
waves, slab, grating, beam = [item["result"] for item in solve(additional)]
assert abs(waves["field"][0][0][1] - 1) < 1e-12
assert 1.45 < slab["modes"][0]["n_eff"] < 2
assert abs(grating["balance_error"]) < 1e-10
assert abs(beam["bands"]["pump"]["transmitted_W"] - 0.96) < 1e-12

ports, plate, finite, fit = [item["result"] for item in solve([
    dict(task="ports", wavelength_nm=1000, basis="TE0",
         sections=[dict(beta_rad_m=6283185.307179586, length_nm=250)]),
    dict(task="anisotropic", wavelength_nm=600, substrate_n=1,
         layers=[dict(n_u=2, n_v=1, axis_deg=45, thickness_nm=300)]),
    dict(task="finite", wavelength_nm=532, pitch_nm=20,
         indices=[[1.5, [1.5, 0.04]], [1, 1.5]]),
    dict(task="calibrate", delta_chi2=1, candidates=[dict(substrate_n=1, layers=[])],
         observations=[dict(split="fit", id="a", kind="synthetic", specimen="air",
                            instrument="ideal", quantity="R", value=0, sigma=0.01,
                            source="analytic", samples=[dict(wavelength_nm=500,
                            angle_deg=0, polarization="s", weight=1)])]),
])]
assert abs(ports["S"][1][0][1] - 1) < 1e-12
assert abs(plate["t"][0][1][0] - 1) < 1e-12
assert abs(finite["balance_error_nm"]) < 1e-6
assert fit["retained"] == [0]

delay, back, tol, table = [item["result"] for item in solve([
    dict(task="delay", wavelength_nm=600, polarization="s", substrate_n=1,
         layers=[dict(n=1, thickness_nm=300)]),
    dict(task="backside", wavelength_nm=600, polarization="s", substrate_n=1.5,
         substrate_thickness_nm=1000000, coherence=0),
    dict(task="tolerance", wavelength_nm=532, polarization="s", substrate_n=1.5,
         layers=[dict(n=2, thickness_nm=60)]),
    dict(task="response", device=dict(task="film", substrate_n=1.5),
         source="synthetic", channels=[dict(angle_deg=0, polarization="p")],
         wavelengths_nm=[400, 600]),
])]
assert abs(delay["t"]["gd_fs"] - 300/299.792458) < 1e-9
assert abs(back["R"] - 1/13) < 1e-12
assert abs(tol["nominal"]["R"] - 0.20337791175) < 1e-10
assert abs(table["rows"][0]["T"] - 0.96) < 1e-12

surface = json.loads((Path(__file__).parent.parent / "examples/thermo.json").read_text())
far, dispersion, cells, patches = [item["result"] for item in solve([
    dict(task="farfield", wavelength_nm=500, dx_nm=250, dy_nm=250,
         field=[[[1, 0], [1, 0]]], directions=[[0, 0]]),
    dict(task="dispersion", wavelengths_nm=[950, 1000, 1050], thickness_nm=500,
         n_core=2, n_clad=1.45, polarization="TE", order=0),
    dict(task="cellheat", source="synthetic", device=dict(wavelength_nm=532,
         pitch_nm=20, indices=[[1.5, [1.5, 0.04]], [1, 1.5]]),
         irradiance_W_m2=1e6, width_m=0.001, origin_m=[0, 0, 0],
         axes_bench=[[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
    surface,
])]
assert abs(far["samples"][0]["relative_intensity"] - 1) < 1e-12
assert abs(dispersion["samples"][1]["n_group"] - 2.040735) < 1e-6
assert abs(cells["heat"]["total_W"] - 6.3520909726e-7) < 1e-15
assert abs(patches["samples"][0]["reference_r"][0] - 0.2) < 1e-12

one, zero = [1, 0], [0, 0]
tm, oblique, stokes, ports = [item["result"] for item in solve([
    dict(task="tm", wavelength_nm=532, period_nm=800, thickness_nm=180,
         fill=0.5, ridge_n=1.8, groove_n=1, substrate_n=1.5),
    dict(task="oblique", wavelength_nm=600, angle_deg=35, substrate_n=1.5,
         layers=[dict(n_o=1.5, n_e=1.7, axis=[1, 1, 1], thickness_nm=100)]),
    dict(task="stokes", wavelength_nm=600, substrate_n=1, stokes_W=[1, 0, 0, 1]),
    dict(task="multiport", wavelength_nm=1000, channels=["a", "b"], source="synthetic",
         trials=[dict(incident=[one, zero], outgoing=[zero, one]),
                 dict(incident=[zero, one], outgoing=[one, zero])]),
])]
assert abs(tm["R"] - 0.048828507468) < 1e-9
assert max(map(abs, oblique["balance_error"])) < 1e-10
assert abs(stokes["transmitted_W"][3] - 1) < 1e-12
assert ports["unitary"] and ports["reciprocal"]

csv_path = Path(__file__).parent.parent / "examples/vendor.csv"
cmd = [sys.executable, "-m", "os_photonics.spectra", str(csv_path),
       "--source", "synthetic", "--specimen", "witness", "--instrument", "ideal",
       "--kind", "synthetic", "--wavelength-unit", "um", "--power-unit", "percent"]
spectrum = json.loads(subprocess.check_output(cmd, text=True))
assert len(spectrum["raw_sha256"]) == 64
assert spectrum["rows"][0]["wavelength_nm"] == 532
sample = solve(dict(task="beam", source="synthetic", spectrum=spectrum,
                    rays=[dict(wavelength_nm=532, angle_deg=45, polarization="unpolarized",
                               power_W=1, band="pump")]))["result"]
assert sample["samples"][0]["R"] is None
assert sample["samples"][0]["sigma_T"] == 0.002
assert sample["bands"]["pump"]["transmission_bounds"] == [0.03, 0.03]

from os_photonics.spectra import observations

rows = observations(spectrum, split="fit", quantity="T")
assert len(rows[0]["samples"]) == 2
ids = [row["id"] for row in rows]
calibration = dict(task="calibrate", candidates=[dict(substrate_n=1, layers=[])],
                   delta_chi2=0, observations=rows,
                   correlations={"fit": dict(order=ids, matrix=[[1, 0.5], [0.5, 1]])})
chi = solve(calibration)["result"]["scores"][0]["fit_chi2"]
assert abs(chi - (485**2 - 485*62 + 62**2)/0.75) < 1e-8
try:
    solve(dict(calibration, observations=rows + observations(spectrum, split="holdout",
                                                           quantity="T")))
except ValueError as exc:
    assert "reused" in str(exc)
else:
    raise AssertionError("same spectrum leaked into holdout")

# Exercise every packaged example through both installed entry points.
examples = solve(dict(task="examples"))
assert sorted(examples) == sorted(solve(dict(task="capabilities")))
requests = list(examples.values())
results = solve(requests)
cli_results = subprocess.check_output([sys.executable, "-m", "os_photonics"],
                                      input=json.dumps(requests), text=True)
assert json.loads(cli_results) == results
by_name = {item["input"]["task"]: item["result"] for item in results}
assert by_name["focus"]["samples"][0]["poynting_w_m2"][2] > 0
assert 1.45 < by_name["channel"]["modes"][0]["n_eff"] < 1.47
for pol in ("TE", "TM"):
    assert by_name["convergence"][pol]["status"] == "sampled_changes_within_limits"
print("Python and CLI matched", len(results), "synthetic tasks")

assert abs(by_name["dipoles"]["scattering_nm2"] - 0.01410047262731) < 1e-12
assert abs(by_name["coupling"]["cases"][0]["coupled_fraction"] - 0.371802046468) < 1e-9
assert abs(by_name["coherence"]["pairs"][0]["mu"][1] + 1) < 1e-12

assert abs(by_name["materials"]["samples"][0]["index"][0] - 1.5) < 1e-12
assert abs(by_name["pupil"]["R"] - 0.04) < 1e-12
assert abs(by_name["mie"]["Qsca"] - 1.27986735861) < 1e-9
assert abs(by_name["coupler"]["samples"][0]["cross_power"] - 0.123622785) < 1e-7

from os_photonics import solve_iter

stream_cases = [examples["film"], {"task": "unknown"}, examples["focus"]]
streamed = list(solve_iter(iter(stream_cases)))
assert [row["ok"] for row in streamed] == [True, False, True]
assert streamed[0]["data"]["result"] == by_name["film"]
assert streamed[2]["data"]["result"] == by_name["focus"]
mixed = json.dumps(examples["film"]) + "\n{bad json}\n" + json.dumps(examples["waves"])
process = subprocess.run([sys.executable, "-m", "os_photonics", "--jsonl"],
                         text=True, capture_output=True, input=mixed, timeout=15)
assert process.returncode == 1
outcomes = [json.loads(line) for line in process.stdout.splitlines()]
assert [(r["line"], r["ok"]) for r in outcomes] == [(1, True), (2, False), (3, True)]
assert outcomes[-1]["data"]["result"] == by_name["waves"]

# Reuse the installed JSONL worker for the following sequential cases.
# Close explicitly so a nonzero worker exit fails this script. The exit
# hook also releases it on an earlier assertion or exception.
import atexit
from contextlib import ExitStack
_worker_scope = ExitStack()
atexit.register(_worker_scope.close)
run_case = _worker_scope.enter_context(session())

catalog = run_case(dict(task="catalog"))
assert catalog.keys() == examples.keys()
for task, record in catalog.items():
    guide = Path(__file__).parent.parent / record["guide"]
    assert guide.is_file() and record["description"], task

assert abs(by_name["taper"]["retained_fraction"] - 1) < 1e-9
near, far = by_name["nearfield"]["samples"]
assert near["far"]["E_error"]["relative"] > 1
assert far["far"]["E_error"]["relative"] < 0.01

uncertainty = sample["bands"]["pump"]["uncertainty"]
assert uncertainty["T"]["sigma_W"] == 0.002
assert uncertainty["R"]["sigma_W"] is None

study_cmd = [sys.executable, "-m", "os_photonics.study"]
saved = json.loads(subprocess.check_output(
    study_cmd + ["record", "--source", "synthetic normal flux test"],
    input=json.dumps(examples["film"]), text=True))
replay_cmd = study_cmd + ["replay", "--atol", "1e-12", "--rtol", "1e-10"]
check = json.loads(subprocess.check_output(replay_cmd, input=json.dumps(saved), text=True))
assert check["matches"] and not check["changed_engine_fields"]
saved["result"]["R"] += 0.01
saved["engine"]["node"] = "other runtime"
mismatch = subprocess.run(replay_cmd, input=json.dumps(saved), capture_output=True, text=True)
assert mismatch.returncode == 1
report = json.loads(mismatch.stdout)
assert report["first_differences"][0]["path"] == ["R"]
assert report["changed_engine_fields"] == ["node"] and report["mismatches"] == 1

assert abs(by_name["bragg"]["R"] - 0.58002565838597) < 1e-10
retrieved = by_name["retrieval"]
assert retrieved["predictions"][-1]["role"] == "holdout"
assert retrieved["predictions"][-1]["relative_l2"] < 1e-12

assert abs(by_name["collect"]["collected_W"] - 0.86421706226) < 1e-9
assert abs(by_name["lattice"]["balance_error"]) < 1e-10

assert abs(by_name["cone"]["bands"]["pump"]["balance_error_W"]) < 1e-12
assert abs(by_name["facet"]["guided_T"] - 0.989337) < 1e-6

from os_photonics.deposition import import_batch
from tempfile import TemporaryDirectory

folder = csv_path.parent
raw = (folder / "batch.json").read_text()
command = [sys.executable, "-m", "os_photonics.deposition",
           str(folder / "constants.csv"), str(folder / "thickness.csv")]
imported = json.loads(subprocess.check_output(command, text=True, input=raw))
batch_result = run_case(imported)["result"]["scenarios"][0]
assert abs(batch_result["mean"]["R"] - 0.09) < 1e-12
assert batch_result["pass_fraction"] == 0.75
from math import asin, pi
strip = dict(source="synthetic slope bound", x_mm=[0, 2], y_mm=[-.001, .001],
             shape=[128, 1], slope_nm_per_mm=[37.5, 0], error_nm=[0, 0])
def batch_area(**changes):
    request = dict(imported, footprint=dict(strip, **changes))
    return run_case(request)["result"]["scenarios"][0]["footprint"]

area = batch_area()
print("Uniform strip", area)
lo, hi = area["mean"]["R"]
assert lo <= .2 <= hi and hi-lo < .003
lo, hi = area["pass_fraction"]
assert lo <= 2*asin(4/9)/pi <= hi and hi-lo <= 1/128
try:
    batch_area(slope_nm_per_mm=[37, 0])
except ValueError as err:
    assert "Conflicting" in str(err)
else:
    raise AssertionError("Impossible thickness gradient accepted")
relaxed = batch_area(slope_nm_per_mm=[37, 0], error_nm=[1, 0])
assert relaxed["unresolved_fraction"] > area["unresolved_fraction"]
from math import erf, exp, sin, sqrt
def beam_strip(x0, x1):
    beam = dict(center_x_mm=[x0,x1], center_y_mm=[0,0], radius_mm=[.5,.001], power_W=1)
    return batch_area(gaussian=beam)["gaussian"]

def strip_reference(center,radius=.5):
    # Independent midpoint integral for one feasible linear thickness field.
    dy_mass = erf(sqrt(2))
    caught = dy_mass*(erf(sqrt(2)*(2-center)/radius)+erf(sqrt(2)*center/radius))/2
    reflected = 0
    for i in range(4096):
        x = (i+.5)/2048
        v = 9*sin(pi*x/4)**2
        reflected += sqrt(2/pi)/radius*exp(-2*((x-center)/radius)**2)*v/(16+v)
    return caught, reflected*dy_mass/2048

for left, right in [(0,0), (2,2), (0,.05), (0,2)]:
    beam_power = beam_strip(left,right)
    for center in [left, (left+right)/2, right]:
        caught, reflected = strip_reference(center)
        for key, value in [("intercepted_W", caught), ("outside_W", 1-caught),
                           ("reflected_W", reflected), ("transmitted_W", caught-reflected)]:
            lo, hi = beam_power[key]
            assert lo <= value <= hi, (center,key,value,lo,hi)
assert beam_strip(0,0)["reflected_W"][1] < .010
assert beam_strip(0,.05)["reflected_W"][1] > .010
assert strip_reference(.05)[1] > .010
assert beam_strip(2,2)["reflected_W"][0] > .16
assert beam_strip(2,2)["on_passing_area_W"][1] < 1e-8
print("Gaussian registration", beam_strip(0,.05))

def split_strip(radius=.5,slit=None,**changes):
    sensor = dict(axis="x",source="synthetic pickup",edges_mm=[-.3,0,.3],
                  left_e=[9999,10001],right_e=[9999,10001],saturated=False,simultaneous=True)
    sensor.update(changes)
    beam = dict(center_x_mm=[0,.05],center_y_mm=[0,0],
                radius_mm=[radius,.001],power_W=1,split_sensor=sensor)
    if slit is not None:
        beam["slit_sensor"]=slit
    return batch_area(gaussian=beam)["gaussian"]

balanced = split_strip()
xlo,xhi = balanced["registration"]["center_mm"]
assert xlo==0 and abs(xhi-.00004699861149)<1e-11 and balanced["reflected_W"][1]<.01
# Independent integrals for an off-center image with a finite reference pupil.
def pickup(a,b):
    return 1e5*(erf(sqrt(2)*(b-.04)/.5)-erf(sqrt(2)*(a-.04)/.5))/2
def hard(v):
    return [v-.1,v+.1]
shifted = split_strip(left_e=hard(pickup(-.3,0)),right_e=hard(pickup(0,.3)))
xlo,xhi = shifted["registration"]["center_mm"]
assert .03999<xlo<=.04<=xhi<.04001
for invalid in [dict(saturated=True),dict(simultaneous=False),dict(right_e=[1,2])]:
    try:
        split_strip(**invalid)
    except ValueError:
        pass
    else:
        raise AssertionError("invalid split-sensor readings")
print("Split reference",balanced,shifted["registration"])

uncertain = split_strip(radius=[.46,.54])
narrow,wide = [strip_reference(0,r)[1] for r in (.46,.54)]
low,high = uncertain["reflected_W"]
assert low<=narrow<.010<wide<=high
assert .00005388<uncertain["registration"]["center_mm"][1]<.00005390
# Between two exterior endpoints, aperture mass peaks at an interior radius.
from math import log
pickup_beam = dict(center_x_mm=[0,0],center_y_mm=[0,0],radius_mm=[[1,5],.001],power_W=1)
outside = batch_area(x_mm=[1,2],gaussian=pickup_beam)["gaussian"]
def aperture(r):
    return erf(sqrt(2))*(erf(2*sqrt(2)/r)-erf(sqrt(2)/r))/2
assert max(aperture(1),aperture(5))+.02 < aperture(sqrt(6/log(2)))
assert abs(outside["intercepted_W"][1]-aperture(sqrt(6/log(2))))<1e-11
print("Variable beam radii",uncertain,narrow,wide)

slit_control = dict(axis="x",source="synthetic aperture",edges_mm=[-.25,.25],
                    incident_fraction=[.68268,.68270],simultaneous=True,saturated=False)
resolved = split_strip([.46,.54],slit_control)
r0,r1 = resolved["width_readout"]["radius_mm"]
assert .49998<r0<=.5<=r1<.50002 and resolved["reflected_W"][1]<.010
assert erf(sqrt(2)*.25/.54)<.68268<erf(sqrt(2)*.25/.5)<.68270
for bad in [dict(saturated=True),dict(incident_fraction=[.1,.2]),dict(edges_mm=[.1,.3])]:
    try:
        split_strip([.46,.54],dict(slit_control,**bad))
    except ValueError:
        pass
    else:
        raise AssertionError("invalid slit accepted")
print("Width monitor",resolved)

# Synthetic replacement indices. Back-propagate the exit fields through
# characteristic matrices and compare the net flux drop in the rear film.
import cmath
def loss_reference(x, wavelength, degrees, pol):
    sx = sin(degrees*pi/180)
    y = (1-sx*sx)**(.5 if pol == "s" else -.5)
    E, H = 1, y
    for n, d in [(1.5+.06j, 200), (2+.1j, 150-37.5*x)]:
        q = cmath.sqrt(n*n-sx*sx)
        adm = q if pol == "s" else n*n/q
        phase = 2*pi*q*d/wavelength
        c, s = cmath.cos(phase), -1j*cmath.sin(phase)
        E, H = c*E+s*H/adm, s*adm*E+c*H
        if d == 200:
            rear = (E*H.conjugate()).real-y
    scale = y*abs((E+H/y)/2)**2
    return ((E*H.conjugate()).real-y)/scale, rear/scale

loss_rays = [(600,30,"s",1),(550,45,"p",2)]
loss_test = dict(imported, provenance={"source":"synthetic replacement"},
                 layers=[dict(l,n=n) for l,n in zip(imported["layers"],[[2,.1],[1.5,.06]])],
                 samples=[dict(wavelength_nm=w, angle_deg=a, polarization=p, weight=f)
                          for w,a,p,f in loss_rays],
                 footprint=dict(strip, method="taylor", layer_span=[1,2],
                                gaussian=dict(center_x_mm=[0,0], center_y_mm=[0,0],
                                              radius_mm=[.5,.001], power_W=1)))
loss_box = run_case(loss_test)["result"]["scenarios"][0]["footprint"]["gaussian"]
reference = [0.,0.]
for i in range(1024):
    x = (i+.5)/512
    mass = erf(sqrt(2))*sqrt(2/pi)/.5*exp(-2*(x/.5)**2)/512
    for w,a,p,f in loss_rays:
        for k,v in enumerate(loss_reference(x,w,a,p)):
            reference[k] += v*mass*f/3
for key,value in zip(["absorbed_W","selected_absorbed_W"],reference):
    lo,hi = loss_box[key]
    assert lo <= value <= hi and hi-lo < .001, (key,value,lo,hi)
assert loss_box["selected_absorbed_W"][1] < .085 < loss_box["absorbed_W"][0]
print("Layer absorption on strip", reference, loss_box)

def colored_strip(centers):
    footprint = dict(loss_test["footprint"])
    profile = footprint.pop("gaussian")
    profiles = [dict(row,center_x_mm=[c,c],center_y_mm=[0,0],radius_mm=profile["radius_mm"])
                for c,row in zip(centers,loss_test["samples"])]
    footprint["ray_beams"]=dict(source="synthetic split image",profiles=profiles,power_W=1)
    r = run_case(dict(loss_test,footprint=footprint))["result"]
    return r["scenarios"][0]["footprint"]["ray_beams"]

color_results = []
for centers in [(0,0),(0,2),(2,0)]:
    detected = colored_strip(centers)
    color_results.append(detected["selected_absorbed_W"])
    assert abs(detected["intercepted_W"][0]-loss_box["intercepted_W"][0])<1e-12
    for c,(w,a,p,f),sample in zip(centers,loss_rays,detected["samples"]):
        expected = [0.,0.]
        for i in range(1024):
            x = (i+.5)/512
            mass = erf(sqrt(2))*sqrt(2/pi)/.5*exp(-2*((x-c)/.5)**2)/512
            for k,v in enumerate(loss_reference(x,w,a,p)):
                expected[k] += v*mass*f/3
        for key,value in zip(["absorbed_W","selected_absorbed_W"],expected):
            lo,hi = sample[key]
            assert lo<=value<=hi
assert color_results[2][1]<color_results[0][0]<=color_results[0][1]<.085<color_results[1][0]
print("Chromatic beam overlay",color_results)

def joint_reading(allowed,monitor=None):
    fp = dict(loss_test["footprint"])
    base_spot = fp.pop("gaussian")
    fp["spot_marginals"]=dict(source="synthetic two-mode illumination",quantity="selected_A",
        power_W=1,allowed=allowed,spots=[dict(weight=1,center_x_mm=[c,c],
        center_y_mm=[0,0],radius_mm=base_spot["radius_mm"]) for c in (0,2)])
    if monitor is not None:
        fp["spot_marginals"]["monitor"]=monitor
    return run_case(dict(loss_test,footprint=fp))["result"]["scenarios"][0]["footprint"]["coupling"]

joint = joint_reading([[True,True],[True,True]])
assert joint["lower"]["range_W"][1]<.085<joint["upper"]["range_W"][0]
# All couplings parameterized by first-spot, first-line weight t.
for t in [0,1/6,1/3]:
    flow = [[t,.5-t],[1/3-t,1/6+t]]
    for k in (0,1):
        value = sum(flow[i][j]*joint["coefficients"][i][j][k] for i in (0,1) for j in (0,1))
        assert joint["range_W"][0]<=value<=joint["range_W"][1]
assert joint_reading([[False,True],[True,True]])["range_W"][1]<.085
assert joint_reading([[True,True],[False,True]])["range_W"][0]>.085
print("Spot marginals",joint["range_W"])
def tagged_spot(measured):
    return joint_reading([[True,True],[True,True]],dict(
        source="synthetic tagged line",wavelength_nm=600,response=[.9,.1],
        range_W=measured,simultaneous=True,saturated=False))
for observation,below in [([.03,.04],True),([.29,.30],False)]:
    conditioned = tagged_spot(observation)
    assert conditioned["status"]=="bounded"
    l,h = conditioned["range_W"]
    assert (h<.085 if below else l>.085)
    for key in ["lower","upper"]:
        plan = conditioned[key]["flow"]
        t = plan[0][0]
        assert observation[0]-1e-12<=.1/3+.8*t<=observation[1]+1e-12
    print("Tagged illumination",observation,conditioned["range_W"])
assert tagged_spot([.4,.42])["status"]=="incompatible"
def leaky_pickup(limit):
    return joint_reading([[True,True],[True,True]],dict(
        source="synthetic leaky reference",wavelength_nm=600,
        response=[[.89,.91],[.09,.11]],background_response=[[0,limit],[0,limit]],
        range_W=[.29,.30],simultaneous=True,saturated=False))
small_leak=leaky_pickup(.005)
large_leak=leaky_pickup(.4)
assert small_leak["range_W"][0]>.085
assert abs(small_leak["lower"]["flow"][0][0]-.3125)<1e-10
assert large_leak["lower"]["range_W"][1]<.085<large_leak["upper"]["range_W"][0]
# Either allocation reproduces .30 W at a different allowed background.
for endpoint in ("lower","upper"):
    t=large_leak[endpoint]["flow"][0][0]
    required=(.30-.1/3-.8*t)*1.5
    assert -1e-12<=required<=.4+1e-12
print("Pickup leakage",small_leak["range_W"],large_leak["range_W"])

def ratio_pickup(counts,r,bg,den=(2500,2500)):
    return joint_reading([[True,True],[True,True]],dict(
        source="synthetic common scale",wavelength_nm=600,response=[.9,.1],
        ratio=dict(numerator_e=counts,denominator_e=den,response=r,background_response=bg),
        simultaneous=True,saturated=False))
flat = ratio_pickup([2900,3000],[.25,.25],[.25,.25])
assert flat["range_W"][0]>.085
assert ratio_pickup([5800,6000],[.25,.25],[.25,.25],(5000,5000))["range_W"]==flat["range_W"]
redundant = ratio_pickup([2500,2500],[.9,.1],[0,0])
assert redundant["range_W"][0]<.085<redundant["range_W"][1]
spectral = ratio_pickup([2250,2250],[.8,.2],[.1,.1])
assert spectral["range_W"][0]>.085
assert abs(spectral["lower"]["flow"][0][0]-1/3)<1e-10
for ref,den in [([0,0],[2500,2500]),([.25,.25],[0,10])]:
    try:
        ratio_pickup([2500,2500],ref,[0,0],den)
    except ValueError:
        pass
    else:
        raise AssertionError("dark normalization")
print("Relative pickup",flat["range_W"],redundant["range_W"],spectral["range_W"])
assert len(imported["provenance"]["constants_sha256"]) == 64
with TemporaryDirectory() as tmp:
    partial = Path(tmp) / "partial.csv"
    partial.write_text("\n".join((folder / "thickness.csv").read_text().splitlines()[:-1]))
    try:
        import_batch(json.loads(raw), folder / "constants.csv", partial)
    except ValueError as error:
        assert "incomplete" in str(error)
    else:
        raise AssertionError("partial layer accepted")

assert by_name["inverse"]["conditioning"]["rank"] == 1
assert by_name["inverse"]["conditioning"]["condition_number"] is None
assert abs(by_name["radiation"]["radiated_W_m"] - 0.6132754218) < 1e-8

assert abs(by_name["filmports"]["absorbed_W_m"] - 0.71486919544) < 1e-9

assert abs(by_name["ring"]["samples"][0]["drop_power"] - 1) < 1e-12
assert abs(by_name["ellipsometry"]["samples"][0]["psi_deg"] - 16.874494298) < 1e-8

assert abs(by_name["launch"]["modes"][0]["forward_W_m"] - 0.582554) < 1e-6
assert by_name["zernike"]["coverage"] == 0.75
assert abs(by_name["zernike"]["coefficients_m"][2] + 1e-9) < 1e-20

guarded = run_case(dict(task="response", source="synthetic", wavelengths_nm=[400, 600],
    channels=[dict(angle_deg=0, polarization="p")],
    device=dict(task="grating", period_nm=500, thickness_nm=50,
                fill=0.5, ridge_n=1.05, groove_n=1.05),
    adaptive=dict(atol=0.001, max_step_nm=250, max_depth=2),
    grid=dict(harmonics=[1, 2, 3], slices=[8, 16, 32],
              power_atol=0.01, amplitude_atol=0.01)))["result"]
assert guarded["unresolved_knots"] == 0 and guarded["unresolved_intervals"] == 1

assert abs(by_name["aslab"]["fundamental_cutoff_nm"] - 75.250222) < 1e-6
assert abs(by_name["psf"]["psf_per_m2"][0][0] / 4e8 - 1) < 1e-12
for pol in ("TE", "TM"):
    grid = by_name["stackcheck"][pol]["grids"]
    assert grid[-1]["errors"]["max_layer_absolute"] < 6e-6
    assert grid[0]["errors"]["max_layer_absolute"] > 10 * grid[-1]["errors"]["max_layer_absolute"]


def sample(specimen, split, w, value):
    return dict(id=specimen, specimen=specimen, source="Airy", kind="synthetic",
                instrument="ideal", quantity="R", sigma=0.01, value=value, split=split,
                samples=[dict(weight=1, wavelength_nm=w, angle_deg=0, polarization="s")])
request = dict(task="calibrate", delta_chi2=1,
    candidates=[dict(substrate_n=1, layers=[dict(n=2, thickness_nm=d)]) for d in [150,300]],
    specimens=[dict(id="witness", source="synthetic", substrate_n=1.5,
                    layers=[dict(index=0, scale=0.5)]),
               dict(id="part", source="synthetic", substrate_n=1,
                    layers=[dict(index=0, scale=1)])],
    observations=[sample("witness", "fit", 600, 25/121),
                  sample("part", "holdout", 400, 0.36)])
result = run_case(request)["result"]
assert result["retained"] == [0]
assert result["scores"][0]["holdout_chi2"] < 1e-10

assert abs(by_name["otf"]["samples"][1]["mtf"] - 0.5) < 1e-12
assert abs(by_name["portdata"]["S"][0][1][0] + 1) < 1e-12
assert by_name["spherecheck"]["grids"][3]["status"] == "over_budget"
assert abs(by_name["spherecheck"]["grids"][2]["errors"]["scattering_nm2"]["relative"]
           + 0.08458976) < 1e-7

coherent = run_case(dict(task="spectralports", table=by_name["spectralports"],
                      wavelength_nm=480))["result"]
assert coherent["S"][1][0][0] < -0.998
assert 0.002 < coherent["missing_W_m"] < 0.003

assert abs(by_name["voxelheat"]["volume"]["total_W"] / 3.877215634e-12 - 1) < 1e-8
assert by_name["portfit"]["heldout_rms"] < 1e-12
assert abs(by_name["detector"]["active_W"] - 1.6) < 1e-12

small = dict(task="select", request=examples["film"], paths=[["R"], ["T"]])
selected = run_case(small)
assert selected["input"] == examples["film"]
assert selected["selected"][0]["value"] == by_name["film"]["R"]
assert selected["flags"]["balance_error"] == by_name["film"]["balance_error"]
assert json.loads(subprocess.check_output([sys.executable, "-m", "os_photonics"],
                                        input=json.dumps(small), text=True)) == selected
outcomes = list(solve_iter([dict(small, paths=[["missing"]]), dict(small, echo=False, id="sample")]))
assert not outcomes[0]["ok"] and outcomes[1]["ok"]
assert "input" not in outcomes[1]["data"] and outcomes[1]["data"]["id"] == "sample"

assert by_name["coatedpupil"]["psf"]["axial_strehl"] < 1e-20
assert abs(by_name["portdelay"]["centers"][0]["proper_delays_fs"][0] - 1000/299.792458) < 1e-8
assert by_name["voxeliter"]["status"] == "converged"
assert abs(by_name["voxeliter"]["scattering_nm2"] - 0.22582463483) < 1e-9

assert by_name["volumegrid"]["status"] == "mapped"
assert abs(by_name["volumegrid"]["shift_m"][2]) < 1e-20

assert abs(by_name["encircled"]["samples"][2]["covered_fraction"] - 0.7853981633974483) < 1e-11
return_path = dict(source="synthetic", drive=[[1, 0], [0, 0]],
                   return_matrix=[[[0, 0], [0.999, 0]], [[0.999, 0], [0, 0]]])
loop = run_case(dict(examples["network"], wavelengths_nm=[500],
                  feedback=return_path))["result"]["predictions"][0]["feedback"]
assert abs(loop["condition_number"] - 1) < 1e-10
assert abs(loop["drive_gain"] - 1000) < 1e-8
sphere = run_case(dict(examples["spherecheck"], solver="iterative", match_volume=True,
                    diameters=[4, 5], max_cells=81))["result"]["grids"][-1]
assert sphere["iteration"]["status"] == "converged"
assert abs(sphere["scattering_nm2"] - 224.0658408) < 1e-6

assert abs(by_name["solidangle"]["fraction"] - 0.5) < 1e-11
assert abs(by_name["polarpsf"]["analyzer_W_m2"][0][0] / 2e8 - 1) < 1e-12
assert abs(by_name["fiber"]["n_eff"] - 1.44684792824) < 1e-10
assert abs(by_name["fiber"]["gaussian_power_fraction"] - 0.99296487) < 1e-7

assert abs(by_name["orderbeam"]["collection"]["power"] - 0.9597347746677742) < 1e-10


def point(w):
    return dict(quantity="R", sigma=0.01,
                samples=[dict(wavelength_nm=w, angle_deg=0, polarization="s", weight=1)])
case = dict(task="calibrate", delta_chi2=1e-8,
            candidates=[dict(substrate_n=1, layers=[dict(n=2, thickness_nm=d)])
                        for d in [150,300,450]],
            observations=[dict(point(600), id="fit", kind="synthetic", split="fit",
                               source="Airy", specimen="A", instrument="ideal", value=0)],
            probes=[point(w) for w in [600,400,900]],
            probe_plan=dict(count=2, max_sets=3))
plan = run_case(case)["result"]["probe_plan"]
assert plan["selected"] == [1,2]
assert abs(plan["min_separation"] - 2700/91) < 1e-10

# A 40 fs periodic window folds 50 fs back to 10 fs, while
# differentiating the phase still recovers the true group delay.
import math
pulse = examples["pulse"]
for transit in [10, 50]:
    model = dict(pulse["stack"], layers=[dict(n=1, thickness_nm=transit*299.792458)])
    w = 2*math.pi*299.792458/pulse["omega0_rad_fs"]
    packet, phase = run_case([dict(pulse, stack=model),
                           dict(model, task="delay", wavelength_nm=w, relative_step=1e-4)])
    assert abs(packet["result"]["transmitted"]["peak_time_fs"] - 10) < 1e-12
    assert abs(phase["result"]["t"]["gd_fs"] - transit) < 1e-8
assert abs(by_name["fiberlaunch"]["field_window_fraction"] - 0.04) < 1e-12
assert abs(by_name["fiberlaunch"]["window_coupled_fraction"] - 0.003811754029) < 1e-10

assert abs(by_name["polarimetry"]["stokes_W"][3] - 1) < 1e-12
assert abs(by_name["bend"]["overlap_fraction"] - 0.92391687) < 1e-6
assert abs(by_name["bend"]["energy_residual"]) < 1e-9
fd = by_name["yee"]
quarter = run_case(dict(task="film", polarization="s", wavelength_nm=600,
                     layers=[dict(n=1.5, thickness_nm=100)], substrate_n=1))["result"]
assert abs(quarter["R"] - 25/169) < 1e-12
assert fd["status"] == "within_limits" and abs(fd["R"] - quarter["R"]) < 3e-4
assert abs(complex(*fd["t"]) - complex(*quarter["t"])) < 0.01

assert by_name["recipe"]["status"] == "coordinate_stationary"
assert by_name["recipe"]["stack"]["layers"][0]["thickness_nm"] == 75

assert abs(by_name["mueller"]["matrix"][0][0] - 0.5) < 1e-11
assert by_name["mueller"]["depolarization_index"] < 1e-10
cross = by_name["channelcheck"]
assert abs(cross["baseline"]["modes"][0]["n_eff"] - 1.462805844) < 1e-7
assert cross["mesh"]["wall_span_nm"] == cross["baseline"]["wall_span_nm"]
conducting = run_case(dict(task="yee", wavelength_nm=600, spacing_nm=20,
                        layers=[dict(n=1.5, sigma_S_m=5000, thickness_nm=100)]))["result"]
equiv = run_case(dict(task="film", wavelength_nm=600, polarization="s", substrate_n=1,
                   layers=conducting["equivalent_layers"]))["result"]
assert abs(conducting["discrete_balance_error"]) < 1e-10
assert abs(conducting["A"] - equiv["A"]) < 1e-4

assert by_name["yee2d"]["status"] == "unresolved"
assert "fine_window" in by_name["yee2d"]["reasons"]

assert by_name["polychromatic"]["otf"]["samples"][0]["mtf"] < 1e-12
assert by_name["circuit"]["status"] == "solved"
assert abs(by_name["circuit"]["S"][0][1][0] - 1) < 1e-12
assert abs(by_name["fdfdmode"]["modes"][0]["n_eff"] - 1.900007665) < 1e-7
assert abs(by_name["cylinder"]["scattering_nm"] - 39.74759275) < 1e-7
layers = [dict(indices=[[1, 1.5, 1]], thickness_nm=40),
          dict(indices=[[1, [1.6, 0.02], 1]], shift_x_nm=100, thickness_nm=60)]
rect = run_case(dict(task="lattice", wavelength_nm=532, period_nm=700,
                  period_y_nm=420, layers=layers, slices=64, polarization=[0, 1]))["result"]
assert abs(rect["layer_absorption"][1] - 0.00994555465) < 1e-9

assert by_name["open2d"]["status"] == "converged"
assert abs(by_name["open2d"]["scattering_nm"] - 0.599157898) < 1e-6

assert abs(by_name["pmd"]["dgd_fs"] - 1.250865144) < 1e-7
assert abs(by_name["polefit"]["model"]["Q"] - 1000) < 1e-7
assert abs(by_name["polarchain"]["output"]["stokes_W"][0] - 0.0090973577) < 1e-9

assert abs(by_name["vectorchannel"]["modes"][0]["power_W"] - 1) < 1e-10
assert abs(by_name["polarpulse"]["balance_error_J_m"]) < 1e-25
assert by_name["refine"]["quantized"]["ticks"] == [266]

osc = by_name["oscfit"]
assert osc["status"] == "accepted" and osc["material"]["kind"] == "fitted"
assert abs(osc["strengths"][1] - 0.04) < 1e-6
table = json.loads(json.dumps(by_name["jonestable"]))
assert table["schema"] == "os-photonics/jones-rt/1"
assert table["cells"][0][0]["status"] == "sampled"
weights = [0.5625, 0.1875, 0.1875, 0.0625]
corners = [node for row in table["nodes"] for node in row]
expected = sum(w * complex(*p["t"][0][1]) for w, p in zip(weights, corners))
lookup = run_case(dict(task="jonestable", table=table, wavelength_nm=531,
                    angle_deg=19.5))["result"]
assert lookup["status"] == "interpolated" and abs(complex(*lookup["t"][0][1])-expected) < 1e-12

samples = [dict(wavelength_nm=w, angle_deg=42, polarization="p", weight=1)
           for w in (532, 570)]
targets = [dict(id="T", quantity="T", limit=.8, direction="max", weight=1,
                reduction="mean", samples=samples),
           dict(id="A", quantity="A", limit=.06, direction="min", weight=1,
                reduction="worst", samples=samples)]
held = [dict(t, samples=[dict(samples[0], wavelength_nm=620)]) for t in targets]
layers = [dict(n=osc["material"], thickness_nm=120, bounds_nm=[80, 160]),
          dict(n=1.3, thickness_nm=70, bounds_nm=[40, 150])]
loss_fit = run_case(dict(task="refine", source="synthetic", targets=targets,
                      holdout_targets=held, stack=dict(substrate_n=1.5, layers=layers),
                      scenarios=[dict(id="thick", relative=.01)], quantum_nm=.25,
                      max_evaluations=40))["result"]["quantized"]
assert loss_fit["training"]["meets_limits"]
assert loss_fit["holdout"]["binding"]["score"] < -.06
assert by_name["guideopen"]["status"] == "resolved"

# The separate order reader runs isolated, using only JSON and stdlib.
import tempfile
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp) / "orders.json"
    path.write_text(json.dumps(by_name["ordertable"]), encoding="utf8")
    reader = Path(__file__).parent.parent / "examples" / "read_orders.py"
    def read_order(w):
        query = dict(wavelength_nm=w, angle_deg=0, jones=[[1, 0], [0, 0]],
                     side="T", axis_deg=41, half_angle_deg=2)
        return json.loads(subprocess.check_output([sys.executable, "-I", str(reader), str(path)],
                                                  input=json.dumps(query), text=True))
    for w in (520, 531):
        row = read_order(w)
        assert [o["m"] for o in row["orders"] if o["accepted"]] == [1]
        exact = run_case(dict(examples["ordertable"]["device"], task="orderbeam",
                           harmonics=3, slices=16, wavelength_nm=w, stokes=[1, 1, 0, 0],
                           cone=dict(axis=[0, 0, 1], na=1)))["result"]["orders"]
        target = next(o for o in exact if o["side"] == "T" and o["m"] == 1)
        assert abs(row["collected"]-target["power"]) < (1e-12 if w == 520 else .001)
        if w == 531:
            assert row["interpolation_deficit"] > 0
    assert read_order(550)["status"] == "outside"

layer = dict(n=1.5**.5, thickness_nm=70, bounds_nm=[45, 135])
plate = dict(layers=[layer], back_layers=[layer], substrate_n=1.5,
             substrate_thickness_nm=1e6, coherence=0)
point = dict(angle_deg=0, wavelength_nm=532, polarization="p", weight=1)
target = dict(id="signal", direction="max", quantity="T", weight=1,
              limit=.999, reduction="mean", samples=[point])
both = run_case(dict(task="refine", stack=plate, source="synthetic",
                  targets=[target], quantum_nm=.25))["result"]
assert both["quantized"]["ticks"] == [434, 434]
assert both["quantized"]["training"]["meets_limits"]

mixed_plate = dict(layers=[dict(n=[1.8, .01], thickness_nm=60)], substrate_n=1.5,
                   substrate_thickness_nm=1240, back_layers=[dict(n=1.23, thickness_nm=97)],
                   coherence=.55)
psi = run_case(dict(task="ellipsometry", stack=mixed_plate, reference="tangential",
                 samples=[dict(wavelength_nm=532, angle_deg=51)]))["result"]["samples"][0]
assert psi["rho"] is None and abs(psi["degree"]-.97892340965) < 1e-10
assert abs(psi["delta_deg"]+19.34627244) < 1e-7

ridge = dict(n=1.3, sigma_S_m=4000)
layers = [dict(thickness_nm=80, fill=.5, shift_nm=120, ridge=ridge, groove=dict(n=1)),
          dict(thickness_nm=40, fill=1, ridge=dict(n=1.5, sigma_S_m=2000), groove=dict(n=1))]
source = dict(source="synthetic", incident_W_m2=1000, length_y_m=.001, center_m=[0, 0, 0])
strip = run_case(dict(task="harmonic", wavelength_nm=600, period_nm=480, spacing_nm=40,
                   angle_deg=15, polarization="p", layers=layers, absorption=source))["result"]
assert abs(strip["absorption"]["layer_W"][0]-1.693e-8) < 1e-11

spheres = run_case(dict(task="spherecheck", solver="fft", wavelength_nm=532, radius_nm=60,
                     n=[1.5, .01], diameters=[6, 10, 14], max_cells=1600,
                     polar_nodes=6, azimuth_nodes=12, match_volume=True,
                     iteration_rtol=1e-8, balance_rtol=1e-6))["result"]["grids"]
assert all(s["status"] == "computed" for s in spheres)
assert spheres[-1]["cells"] == 1472
errors = [s["errors"]["scattering_nm2"]["relative"] for s in spheres]
assert .007 < errors[0] < errors[2] < .009 < errors[1]
print(json.dumps(dict(fft_sphere_errors=errors, budget=spheres[-1]["iteration"]["budget"])))

assert abs(by_name["voxfocus"]["absorbed_W"]-6.8561694663e-8) < 1e-15

# Retain cross polarization, power and phase through an isolated standard-library reader.
device = dict(period_nm=900, angle_deg=25, azimuth_deg=55, thickness_nm=140,
              fill=.5, ridge_n=[1.5, .03], groove_n=1)
query = dict(task="ordertable", solver="conical", source="synthetic", device=device,
             harmonics=[3, 4], wavelengths_nm=[590, 610, 650], amplitude_atol=.01)
model = run_case(query)["result"]
reader = Path(__file__).parent.parent / "examples" / "read_vector_orders.py"
with TemporaryDirectory() as directory:
    path = Path(directory) / "orders.json"
    path.write_text(json.dumps(model), encoding="utf8")
    v = [2**-.5, 1j*2**-.5]

    def read_vector(w):
        q = dict(wavelength_nm=w, angle_deg=25, azimuth_deg=55, axis=[0, 0, 1],
                 half_angle_deg=90, jones=[[z.real, z.imag] for z in v])
        return json.loads(subprocess.check_output([sys.executable, "-I", str(reader), str(path)],
                                                  input=json.dumps(q), text=True))

    assert read_vector(625)["status"] == "cutoff"
    for w in (590, 602):
        data = read_vector(w)
        direct = run_case(dict(device, wavelength_nm=w, task="conical", harmonics=4))["result"]
        error = 0
        for row, out in zip(data["orders"], direct["orders"]):
            assert (row["side"], row["m"]) == (out["side"], out["m"])
            p, s = [sum(complex(*z)*u for z, u in zip(r, v)) for r in out["jones"]]
            for a, b, z in zip(out["p_axis"], out["s_axis"], row["field"]):
                error += abs(a*p+b*s-complex(*z))**2
        assert error**.5 < (1e-12 if w == 590 else .01)
        if w == 590:
            assert abs(data["interpolation_deficit"]) < 1e-10
        else:
            assert data["interpolation_deficit"] >= data["projection_deficit"] > 0
        print(json.dumps(dict(vector_orders_nm=w, field_error=error**.5, T=data["collected"],
                              loss=data["layer_loss"], deficit=data["interpolation_deficit"])))

assert abs(by_name["rectfacet"]["fine"]["from_left"]["selected_T"]-.935694)<1e-6
grating = run_case(dict(examples["conical"], nearfield=dict(
    source="synthetic", incident_W_m2=1000, jones=[1, 0],
    probes=[dict(x_nm=225, x_side="-"), dict(x_nm=225, x_side="+"), dict(x_nm=0)]
)))["result"]
ridge, groove, middle = grating["nearfield"]["layers"][0]["planes"][4]["points"]
assert 7.9e8 < ridge["generation_W_m3"] < 8e8
assert groove["generation_W_m3"] == 0

window = by_name["feasible"]
assert window["status"] == "covered" and len(window["predictions"][0]["bands"]) == 2
case = examples["feasible"]
case["observations"][1]["value"] = .10
changed = run_case(case)["result"]
assert changed["boxes"] == window["boxes"] and not changed["predictions"][0]["overlap"]

crystal = run_case(json.loads('{"task":"oblique","wavelength_nm":532,"substrate_n":1.52,"angle_deg":40,"layers":[{"principal_axes":[[0.8,0.6,0],[-0.36,0.48,0.8],[0.48,-0.64,0.6]],"principal_n":[[1.7,0.03],1.5,[1.6,0.01]],"thickness_nm":200}],"excitation":{"source":"synthetic","jones":[[0.7071067811865476,0],[0,0.7071067811865476]],"intervals":32}}'))["result"]
assert abs(crystal["profile"]["A"]-.06992309418) < 1e-10
assert abs(crystal["profile"]["layers"][0]["volume_error"]) < 2e-8

plate = run_case(dict(examples["rectpupil"], stack={"layers":[{"principal_axes":[[0.8,0.6,0],[-0.36,0.48,0.8],[0.48,-0.64,0.6]],"principal_n":[[1.7,0.03],1.5,[1.6,0.01]],"thickness_nm":1250}]}))["result"]["plate"]
assert abs(plate["limit"]-.603339887) < 1e-8
assert plate["eta"] < plate["phase_limit"] < plate["limit"]

supplier = run_case(json.loads('{"task":"beam","source":"synthetic beam","spectrum":{"kind":"synthetic","source":"synthetic vendor","passive_bounds":true,"rows":[{"wavelength_nm":532,"angle_deg":45,"polarization":"unpolarized","T":0.1,"abs_error_T":0.01}]},"rays":[{"polarization":"s","angle_deg":45,"wavelength_nm":532,"band":"pump","power_W":3},{"polarization":"p","angle_deg":45,"wavelength_nm":532,"band":"pump","power_W":1}]}'))
pump = supplier["result"]["bands"]["pump"]
assert abs(pump["transmission_bounds"][1]-.165) < 1e-10

assert abs(by_name["rectopen"]["receive_mode"]["pixel_limit"]-.91461873) < 1e-7
assert abs(by_name["dimer"]["midpoint_Ex"][0]-.789102) < 1e-5
pattern = dict(examples["crossed"], indices=[[1, [2.4, .1], 1], [1, [2.4, .1], [2.4, .1]], [1, 1, 1]])
pattern["nearfield"] = dict(source="synthetic", incident_W_m2=1000,
                            probes=[dict(x_nm=80, y_nm=-68)], compare_harmonics=2)
loss = run_case(pattern)["result"]["nearfield"]
assert abs(loss["operator_error"]) < 2e-6 and abs(loss["volume_error"]) > .0005

growth = by_name["deposition"]
assert growth["path"][-1]["possible_ticks_nm"] == [[296, 304]]
assert growth["final_stack"]["layers"][0]["thickness_nm"] == 300
assert growth["holdout_chi2"] < 1e-12

# Keep the inverse and forward evidence accessible via installed entry points.
assert by_name["physicalfit"]["original"]["status"] == "nonphysical"
assert abs(by_name["physicalfit"]["lower_chi2"]-160000/27) < 1e-6
assert abs(by_name["pupilmix"]["within_line"]-5/6) < 1e-10
assert by_name["growth"]["best_ticks"] == [45, 10]
assert by_name["growthcover"]["predictions"][1]["range"][0] > .95
assert by_name["crossing"]["width_K"][0] > .25
assert by_name["crystalports"]["onsager_error"] < 1e-10
assert by_name["pairtemp"]["means"][0]["incident_K"] > .00024

guide = by_name["rectbound"]
assert guide["status"] == "bound_witness"
assert guide["n_clad"] < guide["fine"]["witness_n_eff"] < guide["slab_upper_n_eff"]
band = by_name["rayleighband"]
assert band["status"] == "sampled" and .14 < band["R"] < .15
assert run_case(dict(examples["rayleighband"], panels=1))["result"]["status"] == "unresolved"
near = by_name["substrate2d"]
far = run_case(dict(examples["substrate2d"], gap_nm=90))["result"]
assert near["status"] == far["status"] == "computed"
assert near["scattering_nm"] < far["scattering_nm"]
assert near["supercritical_nm"] > 2*far["supercritical_nm"]

assert [r["stability"] for r in by_name["thermalloop"]["equilibria"]] == [
    "stable", "unstable", "stable"]

phase = by_name["rectphase"]
assert abs(phase["balance_error_W"]) < 1e-10
assert .114 < phase["plus_W"] < .115 and phase["minus_W"] > 1.88
cap = run_case(dict(task="rayleighband", source="synthetic",
                 device=dict(period_nm=180, thickness_nm=80, fill=1, ridge_n=1.5,
                             groove_n=1, incident_n=1.5, substrate_n=1),
                 lines=[[500, 1], [630, 2]], divergence=dict(half_angle_deg=50),
                 cone=dict(axis=[0, 0, 1], na=.9), panels=2))["result"]
assert abs(cap["collected"] - .529212) < 1e-6
assert abs(cap["T"] - .642940) < 1e-6
line = examples["subfocus"]
square = run_case(dict(line, device=dict(line["device"], tm_cell="square")))["result"]
assert .97 < square["absorbed_W"] / by_name["subfocus"]["absorbed_W"] < .98

pair = run_case(dict(examples["thermalloop"], power_W=.01853, intervals=4))["result"]
assert pair["status"] == "grid_sensitive" and len(pair["missed_pairs"]) == 1
assert abs(pair["missed_pairs"][0]["power_W"] - 1/54) < 1e-12

hold = dict(initial_K=309.678584, duration_s=5, steps=80, atol_K=1e-5)
held = run_case(dict(examples["thermalloop"], power_W=.01999, hold=hold))["result"]
assert held["transient"]["status"] == "sampled"
assert 309.6800 < held["transient"]["history"][-1]["temperature_K"] < 309.6801

strip = by_name["striplimit"]
assert strip["status"] == "computed"
assert .093 < strip["width_error"] < .094 and .001 < strip["grid"]["mesh_error"] < .0011
broad = by_name["rectband"]
assert .963 < broad["fine"]["visibility"] < .965
assert broad["compensation"]["visibility"] > .999
assert abs(broad["basis"]["delta_plus_W"]) > 1
tilted = run_case(dict(task="rayleighband", source="synthetic",
                    device=dict(period_nm=180, thickness_nm=80, fill=1, ridge_n=1,
                                groove_n=1, incident_n=1, substrate_n=1),
                    lines=[[500, 1], [630, 2]], divergence=dict(half_angle_deg=30),
                    cone=dict(axis=[.3420201433256687, 0, .9396926207859084],
                              na=.3090169943749474), panels=2))["result"]
assert abs(tilted["collected"] - .2879117132) < 3e-5

cyl = by_name["subcylinder"]
assert abs(cyl["scattering_nm"] - 16.304702) < 1e-5
assert abs(cyl["absorption_nm"] - 4.030676) < 1e-5
assert 1 < cyl["scattering_nm"] - cyl["grid"]["scattering_nm"] < 1.1
short = run_case(dict(examples["rectband"], length_nm=100, interface_check=True))["result"]
lo, hi = short["interface_check"]["plus_interval_W"]
assert 1.8 < lo < short["interface_check"]["fine"]["plus_W"] < hi <= 2
sector = run_case(dict(task="rayleighband", source="synthetic",
                    device=dict(period_nm=600, thickness_nm=80, fill=.5,
                                ridge_n=1.5, groove_n=1),
                    lines=[[630, 1]], divergence=dict(half_angle_deg=10, azimuths=2),
                    cone=dict(axis=[3**.5/2, 0, .5], na=.3420201433256687)))["result"]
assert sector["status"] == "unresolved" and abs(sector["collected"] - .00461724) < 1e-7

plate = by_name["walkoff"]
assert plate["status"] == "sampled" and abs(plate["residual"]) < 1e-10
assert .168 < plate["reflection"]["total"] < .169
assert .091 < plate["reflection"]["coupled"] < .092

tight = run_case(dict(examples["walkoff"], waist_nm=30000, angular_samples=512))["result"]
assert tight["status"] == "sampled"
assert abs(tight["angular"]["minus_rigid"]["matched_T"] + .00343742) < 1e-7

pair = by_name["angularpair"]
assert .127 < pair["leakage_fraction"][0] < .128
assert .378 < pair["leakage_fraction"][1] < .379
assert abs(pair["sensitivity"]["condition_inf"] - 1.920993) < 1e-5
assert max(pair["sensitivity"]["combined_mW"]) < .019
beam = run_case(dict(task="subcylinder", wavelength_nm=532, radius_nm=60, gap_nm=20,
                  n=[1.5, .02], substrate_n=1.5, polarization="TM",
                  beam=dict(illumination_na=.6, na=1, incident_W_per_m=.001)))["result"]
power = beam["accepted_W_per_m"]
assert beam["status"] == "computed" and 7.66e-6 < power["net"] < 7.68e-6
assert abs(power["net"] - power["interference"] - power["scattered"]) < 1e-15
port = run_case(dict(task="rectopen", wavelength_nm=1000, box_nm=[750, 400], n_exterior=1,
                  polarization="Ey", guide=dict(core_nm=[450, 200], n_core=1.8, n_clad=1.2),
                  instrument=dict(length_nm=180, guide=dict(
                      core_nm=[360, 180], n_core=2.25, n_clad=1.35)),
                  receive=dict(na=.9, uncertainty=dict(phase_rad=.05, rotation_rad=.1),
                               ex=[[[0, 0]]*12]*3, ey=[[[1e-6, 0]]*12]*3)))["result"]
rt = port["roundtrip"]
assert rt["reciprocity_error_normalized"] < 1e-10
assert 2.27e-12 < rt["full"]["guided_W"] < 2.28e-12
assert rt["direct"]["guided_W"] < 2.18e-12

sequential = examples["linepowers"]
for i, row in enumerate(sequential["observations"]):
    for j in range(2):
        assert abs(row["response"][j] - pair["matrix"][i][j]) < 1e-10
        assert abs(row["response_error"][j] - pair["changes"][i][j]) < 1e-10
assert by_name["linepowers"]["powers_mW"][1][0] > .011
a, b = sequential["observations"]
drift = run_case(dict(sequential, observations=[a, dict(b, gain=[.95, 1.05])]))["result"]
assert drift["zero_allowed"] == [False, True]

watched = [dict(row, gain=[.95, 1.05], monitor=dict(
    response=[.1, .1], response_error=[0, 0], net_mW=.103,
    error_mW=.001, window_s=row["window_s"], saturated=False))
    for row in sequential["observations"]]
region = run_case(dict(sequential, observations=watched))["result"]
assert .007 < region["powers_mW"][1][0] < .0071

windows = examples["bandwindows"]
assert abs(by_name["bandwindows"]["mean_T"][1] - .0301) < 1e-10
single = run_case(dict(windows, readings=windows["readings"][:1]))["result"]
assert single["mean_T"] == [0, 1]

registered = run_case(dict(windows, offset_radius_nm=.001))["result"]["registration"]
assert abs(registered["mean_T"][1] - .0801) < 1e-10

def affine_controls():
    axis = dict(source="synthetic",pivot_nm=500,gain=[.999,1.001],offset_nm=[-.001,.001])
    anchor = dict(indicated_nm=532,physical_nm=[531.9999,532.0001])
    requests = [dict(windows,affine=s) for s in
                (dict(axis,gain=[1,1]),axis,dict(axis,anchors=[anchor]))]
    narrow,free,tied = [r["result"]["affine"] for r in run_case(requests)]
    assert abs(narrow["mean_T"][1]-registered["mean_T"][1])<1e-10
    assert .51055<free["mean_T"][1]<.51057
    assert .03511<tied["mean_T"][1]<.03512
    for result in (free,tied):
        w = result["high"]
        def move(x):
            return 500+(x-500)*w["gain"]+w["offset_nm"]
        if result is tied:
            assert abs(move(532)-532)<.0001000001
        rows = [dict(row,range_nm=list(map(move,row["range_nm"]))) for row in windows["readings"]]
        check = run_case(dict(windows,readings=rows))["result"]
        assert abs(check["mean_T"][1]-result["mean_T"][1])<1e-9
    # The maxima and minima require offsets strictly inside the calibration box.
    q = dict(windows,target_nm=[500.5,501.5],readings=[
        dict(id=str(i),range_nm=[500+i,501+i],T=t,abs_error_T=0)
        for i,t in enumerate([.75,.25])],
        affine=dict(axis,gain=[1,1],offset_nm=[-.4,.4]))
    out = run_case(q)["result"]["affine"]
    assert abs(out["high"]["offset_nm"]-.25)<1e-9
    assert abs(out["low"]["offset_nm"]+.25)<1e-9
    def exact(w):
        return dict(indicated_nm=w,physical_nm=[w,w])
    pair = dict(axis,anchors=[exact(530+5/7),exact(540)])
    identity = run_case(dict(windows,affine=pair))["result"]["affine"]
    assert identity["anchor_guard_nm"]>0
    assert abs(identity["mean_T"][1]-.0301)<1e-9
    # Black, clear, black, clear windows. The transmitted width equals
    # one full clear interval plus a fraction of the last clear interval.
    bars = dict(windows,target_nm=[500.25,503.75],readings=[
        dict(id=str(i),range_nm=[500+i,501+i],T=i%2,abs_error_T=0) for i in range(4)],
        affine=dict(axis,pivot_nm=501.5,gain=[.95,1.05],offset_nm=[-.2,.2],
                    anchors=[exact(501.5)]))
    result = run_case(bars)["result"]["affine"]
    for value,g in zip(result["mean_T"],[1.05,.95]):
        assert abs(value-(2.25-.5*g)/3.5)<1e-10
    print("Affine spectral calibration",free,tied,result)

affine_controls()

fringe = by_name["rectscan"]["scan"][1]
assert .50e-12 < fringe["balanced_W"] < .51e-12
assert fringe["basis"]["balanced_delta_W"] > fringe["balanced_W"]
for gap, expected in [(20, 598.906), (21, 733.741)]:
    signal = run_case(dict(task="subcylinder", wavelength_nm=532, radius_nm=60,
                        gap_nm=gap, polarization="TE", panels=4, rtol=1e-7,
                        n=[1.5, .02], substrate_n=1.5, beam=dict(
                            illumination_na=.6, side="upper", na=.4,
                            incident_W_per_m=.001)))["result"]
    assert signal["status"] == "computed"
    assert abs(signal["accepted_W_per_m"]["total"]*1e9 - expected) < .001

shared = dict(windows, target_nm=[530, 531],
              readings=[dict(id="broad", range_nm=[530, 534], T=.25, abs_error_T=0)],
              illumination=dict(source="synthetic", bins=[
                  dict(range_nm=[530, 531], power_W=1), dict(range_nm=[533, 534], power_W=2)]))
mixture = run_case(shared)["result"]["mixture"]
assert abs(mixture["high"]["bound_W"] - 2) < 1e-10
assert mixture["incident_W"] == 3 and mixture["transmitted_W"][0] == 0

matched = run_case(dict(examples["rectscan"], reference_lead_nm=12000, lead_check=True))
at_delay = matched["result"]["scan"][1]
assert at_delay["lead_check"]["sampled_sign"] == "positive"
z = at_delay["cross_W"]
fit = by_name["phasefit"]
for axis, value in zip(("real_W", "imag_W"), z):
    assert fit[axis][0] < value < fit[axis][1]
for f, x in zip(examples["phasefit"]["frames"], [*z, -z[0], -z[1]]):
    assert abs(f["balanced_W"] - 2*x - .4e-12) < 1e-20

sphere = dict(task="interfacebody", semiaxes_nm=[10]*3, height_nm=10.5, n=[2.5, .05],
              substrate_n=2, wavelength_nm=4000, angle_deg=45, polarization="p")
for order, expected in [(32, "unresolved"), (96, "computed")]:
    cut = run_case(dict(task="select", request=dict(sphere, sphere_order=order),
                     paths=[["sphere_static", "normal", "inside_pole"]]))
    assert cut["flags"]["status"] == "computed"
    context = cut["selected"][0]["context"]
    assert context[0]["path"] == ["sphere_static"]
    assert context[0]["flags"]["status"] == expected

a, b = .64, .62
diag = run_case(dict(task="crossed", wavelength_nm=560, period_nm=560/a, period_y_nm=560/b,
                  thickness_nm=80, indices=[[1.5, 1], [1, 1]], staggered_grid=[6, 6],
                  receiver=dict(axis=[a, b, (1-a*a-b*b)**.5], na=.03,
                                stokes=[1, 0, 0, 0], compare_harmonics=2)))["result"]["receiver"]
assert .00265 < diag["refinement"]["collected"] < .00266
assert not diag["staggered"]["collected"] and diag["staggered"]["direction_delta"] < -.00188

from os_photonics.spectra import read_windows
from tempfile import TemporaryDirectory
from hashlib import sha256

windows_file = Path(__file__).resolve().parents[1] / "examples" / "passbands.csv"
window_args = dict(source="synthetic", kind="synthetic", specimen="plate",
                   instrument="boxcar", wavelength_unit="um", power_unit="percent",
                   target_nm=[531.99, 532.01])
loaded = read_windows(windows_file, **window_args)
wire = subprocess.check_output([sys.executable, "-m", "os_photonics.spectra", str(windows_file),
    "--source", "synthetic", "--kind", "synthetic", "--specimen", "plate",
    "--instrument", "boxcar", "--wavelength-unit", "um", "--power-unit", "percent",
    "--target-nm", "531.99", "532.01"], text=True)
assert json.loads(wire) == loaded
assert loaded["raw_sha256"] == sha256(windows_file.read_bytes()).hexdigest()
assert loaded["input_lines"]["right"] == 4
result = json.loads(subprocess.check_output([sys.executable, "-m", "os_photonics"],
                                             input=wire, text=True))
assert result == run_case(loaded) and abs(result["result"]["mean_T"][1] - .0301) < 1e-9
with TemporaryDirectory() as tmp:
    sample = Path(tmp) / "bad.csv"
    for old, new in [("abs_error_T", "sigma_T"), ("45,p", "45,s"),
                     ("left,", "wide,"), ("0.53201", "nan")]:
        sample.write_text(windows_file.read_text().replace(old, new, 1))
        try:
            read_windows(sample, **window_args)
        except ValueError:
            continue
        raise AssertionError("invalid window imported")

# A common unitless absolute tolerance can hide a reversed pW signal.
from os_photonics.study import record, replay
phase_record = record(dict(task="select", request=examples["rectscan"],
                           paths=[["scan", 1, "balanced_W"]]), source="synthetic 75 fs")
assert replay(phase_record, atol=0, rtol=1e-12)["matches"]
phase_record["result"]["selected"][0]["value"] *= -1
assert replay(phase_record, atol=2e-12, rtol=1e-10)["matches"]
power_rule = dict(path=["selected", 0, "value"], atol=1e-18, rtol=1e-10)
with TemporaryDirectory() as tmp:
    rules = Path(tmp) / "rules.json"
    rules.write_text(json.dumps([power_rule]))
    trial = subprocess.run(study_cmd + ["replay", "--atol", "2e-12", "--rtol", "1e-10",
                                        "--tolerances", str(rules)],
                           input=json.dumps(phase_record), text=True, capture_output=True)
    assert trial.returncode == 1
    difference = json.loads(trial.stdout)["first_differences"][0]
    assert difference["path"] == power_rule["path"] and difference["atol"] == 1e-18
for rules in [[power_rule]*2, [dict(power_rule, path=["selected", 0, "missing"])],
              [dict(power_rule, path=["selected", 0, "path"])]]:
    try:
        replay(phase_record, atol=0, rtol=0, tolerances=rules)
    except ValueError:
        continue
    raise AssertionError("ignored invalid path")

# Independent single-film forward recursion supplies the two directional
# measurements and a held-out angle. Fit with interval Airy bounds.
target = dict(task="film", wavelength_nm=532, polarization="s", substrate_n=1,
              layers=[dict(n=2, thickness_nm=180)])
angles = [55, -55, 40]
truths = run_case([dict(target, angle_deg=angle+.3) for angle in angles])
obs = [dict(id=str(i), source="synthetic recursion", instrument="same stage",
            kind="synthetic", quantity="R", specimen="w", split="fit" if i < 2 else "holdout",
            samples=[dict(wavelength_nm=532, angle_deg=angle, polarization="s", weight=1)],
            abs_error=.0001, value=truths[i]["result"]["R"]) for i, angle in enumerate(angles)]
setup = dict(examples["feasible"], observations=obs,
             bounds=dict(n=[2, 2], thickness_nm=[178, 182], witness_scale=[1, 1],
                         angle_offset_deg=[-.5, .5]),
             resolution=dict(n=.01, thickness_nm=.02, witness_scale=.01, angle_offset_deg=.005))
wrong = dict(setup, observations=obs[::2], bounds=dict(setup["bounds"], angle_offset_deg=[0, 0]))
bad, calibrated = [r["result"] for r in run_case([wrong, setup])]
assert not bad["predictions"][0]["overlap"] and bad["boxes"]
assert min(b["bounds"]["thickness_nm"][0] for b in bad["boxes"]) > 180.2
assert calibrated["predictions"][0]["overlap"] and calibrated["boxes"]
for b in calibrated["boxes"]:
    assert all(.285 < x < .317 for x in b["bounds"]["angle_offset_deg"])
    assert all(179.98 < x < 180.02 for x in b["bounds"]["thickness_nm"])

he = by_name["fiberhe"]
assert abs(he["n_eff"] - 1.446842) < 1e-6
assert abs(he["dispersion"]["group_index"] - 1.450607) < 1e-6
assert abs(he["core_power_fraction"] - .786823) < 1e-6

sphere = by_name["submie"]
assert sphere["status"] == "computed"
assert abs(sphere["scattering_nm2"] - 836.370877) < 1e-5
assert abs(sphere["absorption_nm2"] - 486.482526) < 1e-5
pattern_request = {"task":"crossed","wavelength_nm":560,"period_nm":875,"period_y_nm":903.2258064516129,"layers":[{"indices":[[1.5,1],[1,1]],"thickness_nm":60},{"indices":[[1,[1.7,0.02]],[1,1.1]],"shift_x_nm":50,"shift_y_nm":-90,"thickness_nm":35}],"harmonics":1}
pattern = run_case(pattern_request)["result"]
assert abs(pattern["layer_absorption"][1][0] - .0043822) < 1e-7
assert pattern["layer_balance_norm"] < 1e-10

# The same commanded angle can be reached from either side.
motions = [(55, 1), (-55, 1), (55, -1), (-55, -1), (40, -1)]
values = run_case([dict(target, angle_deg=a+.3-.15*d) for a, d in motions])
rows = [dict(obs[0], id=str(i), value=values[i]["result"]["R"],
             split="fit" if i < 4 else "holdout",
             samples=[dict(obs[0]["samples"][0], angle_deg=a, approach=d)])
        for i, (a, d) in enumerate(motions)]
joint = dict(setup, observations=rows, max_boxes=16384,
             bounds=dict(setup["bounds"], backlash_deg=[0, .6]),
             resolution=dict(setup["resolution"], backlash_deg=.01))
fixed = dict(joint, bounds=dict(joint["bounds"], backlash_deg=[0, 0]),
             observations=rows[:2]+[dict(row, split="holdout") for row in rows[2:]])
one, both = [r["result"] for r in run_case([fixed, joint])]
assert one["boxes"] and not any(p["overlap"] for p in one["predictions"])
assert all(.13 < x < .17 for b in one["boxes"] for x in b["bounds"]["angle_offset_deg"])
assert both["boxes"] and both["predictions"][0]["overlap"]
for b in both["boxes"]:
    assert all(.28 < x < .321 for x in b["bounds"]["angle_offset_deg"])
    assert all(.26 < x < .34 for x in b["bounds"]["backlash_deg"])

projection = by_name["fiberport"]
assert abs(projection["forward_to_pupil"] - .78105136) < 1e-7
assert abs(projection["backward_to_pupil"] - .02821506) < 1e-7
annulus = dict(inner_na=1.1, na=1.4, stokes=[1, 1, 0, 0], analyzer=[-1, 0, 0])
low, high = [row["result"] for row in run_case([
    dict(examples["submie"], height_nm=h, collection=annulus) for h in (90, 140)])]
assert low["scattering_nm2"] < high["scattering_nm2"]
assert low["collection"]["collected_nm2"] > 90 > 50 > high["collection"]["collected_nm2"]
assert all(row["collection"]["status"] == "computed" for row in (low, high))
detail = dict(source="synthetic", incident_W_m2=1000, probes=[dict(x_nm=175, y_nm=-120)],
              subpixels=4, z_intervals=4)
layer = run_case(dict(pattern_request, nearfield=detail))["result"]["nearfield"]["layers"][1]
assert abs(layer["operator_A"] - layer["flux_A"]) < 5e-8
assert 3e-5 < abs(layer["volume_A"] - layer["flux_A"]) < 3.1e-5

tilted_body = run_case(dict(task="subvoxel", **{"wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,48],"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[2,1,1],"n":[1.7,0.03]}],"feedback_rtol":1e-10,"collection":{"na":1.48,"inner_na":0.5,"analyzer":[0,0,1],"receive":{"source":"synthetic","irradiance_W_m2":1000000,"origin_xy_nm":[0,0],"reference_sqrt_W":[0.001,0],"phase_rad":[0,1]}},"angle_deg":43,"incident_azimuth_deg":27,"polarization":[[1,0],[0,1]],"basis":True,"heat":{"irradiance_W_m2":1000000,"source":"synthetic"}}))["result"]
assert tilted_body["basis"]["receive"]["status"]=="computed"
assert abs(tilted_body["heat"]["power_W"]-5.81721395e-12)<1e-18
through_glass = run_case(dict(task="subvoxel",wavelength_nm=532,substrate_n=1.5,incident_side="substrate",
    angle_deg=56,pitch_nm=20,origin_nm=[0,0,32],feedback_rtol=1e-10,
    cells=[dict(ijk=[0,0,0],n=[1.5,.02])]))["result"]
assert through_glass["illumination"]["evanescent"]
assert abs(through_glass["absorption_nm2"]-4.12787)<1e-5
annulus = run_case({"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,32],"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[2,1,1],"n":[1.7,0.03]}],"feedback_rtol":1e-10,"glass_pupil":{"na":1.4,"inner_na":0.8,"source":"synthetic","power_W":0.001,"origin_xy_nm":[9,15]},"collection":{"na":1.4,"inner_na":0.8,"analyzer":[1,0,0],"receive":{"source":"synthetic","origin_xy_nm":[9,15],"phase_rad":[0,1.57],"reference_sqrt_W":[0.0001,0]}}})["result"]
assert annulus["collection"]["receive"]["status"]=="computed"
assert annulus["beam"]["receive"]["change_W"]<0
assert annulus["beam"]["status"]=="computed"
assert abs(annulus["beam"]["balance_error_W"])<1e-15
assert abs(annulus["heat"]["power_W"]-6.20837836e-8)<1e-15
monitor = run_case({"task":"deposition","source":"synthetic monitor","kind":"synthetic","instrument":"ideal","specimen":"air witness","base":{"substrate_n":1,"layers":[]},"layer":{"n":2},"quantum_nm":1,"max_tick":75,"rate_nm_s":[0.5,1.2],"delta_chi2":1,"frames":[{"time_s":30,"observations":[{"id":"0","split":"fit","quantity":"R","value":0.08781409693433817,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}],"window_s":[10,30]}]},{"time_s":60,"observations":[{"id":"1","split":"fit","quantity":"R","value":0.2934895302912123,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}],"window_s":[40,60]},{"id":"end","split":"holdout","quantity":"R","value":0.33721549620917757,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}]}]}]})["result"]
assert [v["thickness_nm"] for v in monitor["path"]]==[30,60]
assert monitor["holdout_chi2"]<1e-15
varying = run_case({"task":"deposition","source":"synthetic monitor","kind":"synthetic","instrument":"ideal","specimen":"air witness","base":{"substrate_n":1,"layers":[]},"layer":{"n":2},"quantum_nm":1,"max_tick":75,"rate_nm_s":[0.5,1.5],"delta_chi2":1,"frames":[{"time_s":60,"observations":[{"id":"1","split":"fit","quantity":"R","value":0.16189742623011072,"sigma":0.0005,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}],"window_s":[0,60]},{"id":"end","split":"holdout","quantity":"R","value":0.33721549620917757,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}]}]}],"rate_model":"tickwise"})["result"]["path"][0]
assert varying["possible_ticks_nm"]==[[47,73]]
assert varying["readings"][1]["supported"]["closest_abs_z"]<1e-9
simultaneous = run_case({"task":"deposition","source":"synthetic monitor","kind":"synthetic","instrument":"ideal","specimen":"air witness","base":{"substrate_n":1,"layers":[]},"layer":{"n":2},"quantum_nm":1,"max_tick":75,"rate_nm_s":[0.5,1.5],"delta_chi2":1,"frames":[{"time_s":60,"observations":[{"id":"1","split":"fit","quantity":"R","value":0.16189742623011072,"sigma":0.0005,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}],"window_s":[0,60]},{"id":"end","split":"holdout","quantity":"R","value":0.33721549620917757,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}]},{"id":"other","split":"fit","quantity":"R","value":0.22540171584659274,"sigma":0.0005,"samples":[{"angle_deg":0,"wavelength_nm":400,"polarization":"s","weight":1}],"window_s":[0,60]}]}],"rate_model":"tickwise"})["result"]
assert simultaneous["path"][0]["possible_ticks_nm"]==[[53,66]]
continuous_growth = by_name["dwellcover"]["ranges_nm"]
assert len(continuous_growth)==1 and 50<continuous_growth[0][0]<60<continuous_growth[0][1]<69
continuous_trials = run_case(dict(examples["dwellcover"],trial_nm=[53,60,66]))["result"]["trials"]
assert all(v["status"]=="witness" for v in continuous_trials)
grid_body = by_name["subvoxel"]
assert grid_body["status"] == "computed"
assert 2.74 < sphere["scattering_nm2"]-grid_body["scattering_nm2"] < 2.75
assert abs(grid_body["sphere"]["volume_error_nm3"]) < 1e-7
alignment = run_case([dict(examples["fiberport"], tilt_xy=t, max_relative_drop=.05)
                   for t in ([.25, 0], [0, .25])])
assert [r["result"]["alignment"]["status"] for r in alignment] == ["outside", "within"]
front = dict(indices=[[[1.5, .01], 1], [1, 1]], shift_x_nm=-130, shift_y_nm=-210, thickness_nm=60)
stack = dict(pattern_request, layers=[front, pattern_request["layers"][1]])
heat = [r["result"]["nearfield"]["heat"] for r in run_case([
    dict(stack, nearfield=dict(source="synthetic", incident_W_m2=1000, z_intervals=4,
         volume=dict(origin_m=[1e-6, 2e-6, 3e-6], atol=.001, stack_shape=[2, 2, nz])))
    for nz in (3, 19)])]
assert all(h["status"] == "mapped" and abs(h["balance_error_W"]) < 1e-25 for h in heat)
assert heat[0]["spill_W"] > .07*heat[0]["total_W"] and heat[1]["spill_W"] < 1e-25

higher = by_name["fiberhigher"]
assert not higher["single_mode"] and abs(higher["cutoff_radius_nm"] - 396.380) < .001
assert [m["name"] for m in higher["modes"]] == ["TE01", "TM01"]
assert all(abs(mode["n_eff"] - index) < 1e-6
           for mode, index in zip(higher["modes"], (1.193152, 1.082400)))
base = run_case(dict(examples["fiberhigher"], radius_nm=350))["result"]
assert base["single_mode"] and not base["modes"]
cone = dict(inner_na=1.1, na=1.4, analyzer=[-1, 0, 0])
pixel = run_case(dict(examples["subvoxel"], collection=cone))["result"]["collection"]
exact = low["collection"]
assert pixel["status"] == "computed"
assert .38 < exact["collected_nm2"]-pixel["collected_nm2"] < .40
assert .22 < pixel["selected_nm2"]-exact["selected_nm2"] < .23

shared_band = run_case({"task":"bandbound","stack":{"layers":[{"n":1.6,"thickness_nm":415}],"substrate_n":1},"range_nm":[599.99,600.01],"method":"affine","layer_radius_nm":[0.5],"channels":[{"angle_deg":0,"weight":1,"polarization":"s"},{"angle_deg":60,"weight":1,"polarization":"s"}],"max_intervals":3})["result"]
assert shared_band["independent_lower"] < .858 < .859 < shared_band["mean_T"][0]
assert .00162 < shared_band["channel_gain"] < .00163

spot_case = {"task":"bandbound","stack":{"layers":[{"n":1.6,"thickness_nm":415}],"substrate_n":1},"range_nm":[599.99,600.01],"method":"affine","layer_radius_nm":[0.5],"channels":[{"angle_deg":0,"weight":1,"polarization":"s"},{"angle_deg":60,"weight":1,"polarization":"s"}],"max_intervals":3}
for i, row in enumerate(spot_case["channels"]):
    row.update(xy_mm=[i, 0], radius_mm=.125)
ranges = run_case([dict(spot_case, layer_slope_nm_per_mm=[g]) for g in (.2, .4, .8)])
assert ranges[0]["result"]["mean_T"][0] > .859 > ranges[1]["result"]["mean_T"][0]
assert ranges[2]["result"]["channel_gain"] == 0

split_range = run_case({"task":"bandbound","stack":{"substrate_n":1,"layers":[{"n":2,"thickness_nm":200}]},"method":"affine","range_nm":[500,800],"angle_deg":60,"p_measure_fraction":[0.5,0.5],"max_intervals":128,"tolerance":0.001})["result"]
assert split_range["constant_split_T"][0] > .83
assert split_range["mean_T"][0] < .725 < .956 < split_range["mean_T"][1]

def spectral_balance_controls():
    q = examples["spectralbalance"]
    lo,hi = by_name["spectralbalance"]["range"]
    assert lo==0 and 0<=hi-(2/3**.5-1)<1e-8
    # Unit reflection on the blue interval and transmission on the red.
    cut = 1/3**.5
    assert abs(1-cut**2-2/3)<1e-12
    assert abs(2*(1-cut)-(1-cut)**2-2/3)<1e-12
    rows = [dict(r,value=v,response=q["target"]["response"])
            for r,v in zip(q["readings"],(.3,.5))]
    full = dict(q,readings=rows)
    partial = dict(full,collection="partial")
    missing = dict(partial,target=dict(q["target"],quantity="missing"))
    impossible = dict(full,readings=[dict(r,value=.65) for r in rows])
    a,b,c,d = [r["result"] for r in run_case([full,partial,missing,impossible])]
    assert d["status"]=="inconsistent" and d["range"] is None
    assert b["range"][0]==0 and abs(b["range"][1]-.2)<1e-8
    for r in [a,c]:
        assert max(abs(x-.2) for x in r["range"])<1e-8
    wing = dict(group="shared",source="synthetic",fraction=.1)
    same = dict(full,readings=[dict(r,wing=wing) for r in rows])
    distinct = dict(full,readings=[dict(r,wing=dict(wing,group=r["id"])) for r in rows])
    matched = dict(same,target=dict(q["target"],wing=wing))
    for expected,res in zip([(1/9,2/9),(1/9,1/3),(.2,.2)],
                            run_case([same,distinct,matched])):
        assert max(abs(v-w) for v,w in zip(expected,res["result"]["range"]))<1e-8
    print("Spectral balance",lo,hi,a["range"],b["range"],c["range"])

spectral_balance_controls()
edge = by_name["slitbound"]
assert edge["status"] == "outer_only"
assert 2**-.5 <= edge["mean_T"][1] < 2**-.5 + 1e-8

slit = examples["slitbound"]
def spectrum_controls():
    q = dict(slit,witness=True)
    row = q["readings"][0]
    triangle = row["response"]
    result,tied = [v["result"]["spectra"] for v in run_case(
        [q,dict(q,target=triangle)])]
    def triangle_area(x):
        return (x-530)**2/8 if x<=532 else 1-(534-x)**2/8
    def uniform_area(x):
        return min(1,(x-530)/.4)
    def integrate(r,primitive):
        value = sum(p["weight"]*sum(primitive(b)-primitive(a) for a,b in p["intervals_nm"])
                    for p in r["parts"])
        return 1-value if r["complement"] else value
    for r in result.values():
        assert abs(integrate(r,triangle_area)-.01)<1e-12
        assert abs(integrate(r,uniform_area)-r["target_T"])<1e-12
        assert abs(r["gap"])<4e-9
    assert abs(result["high"]["target_T"]-2**-.5)<1e-11
    assert abs(result["low"]["target_T"])<1e-12
    for r in tied.values():
        assert abs(integrate(r,triangle_area)-.01)<1e-12
        assert abs(r["target_T"]-.01)<1e-12
    paired = json.loads('{"task":"slitbound","source":"synthetic slit","kind":"synthetic","instrument":"ideal","specimen":"plate","angle_deg":45,"polarization":"s","target":{"source":"left","rows":[[500,1],[501,1]]},"readings":[{"id":"r0","T":0.5,"abs_error_T":0,"response":{"source":"tri","rows":[[500,1],[502,0]]}},{"id":"r1","T":0.5,"abs_error_T":0,"response":{"source":"tri","rows":[[500,0],[502,1]]}}],"witness":true}')
    joint = run_case(paired)["result"]
    assert joint["spectra"]["status"]=="replayed"
    for i,key in enumerate(("low","high")):
        r = joint["spectra"][key]
        spans = [(a-500,b-500) for a,b in r["intervals_nm"]]
        area = sum(b-a for a,b in spans)
        first = sum((b*b-a*a)/4 for a,b in spans)
        assert abs(first-.5)<1e-10 and abs(area-first-.5)<1e-10
        left = sum(max(0,min(1,b)-a) for a,b in spans)
        assert abs(left-r["target_T"])<1e-11
        exact = 2**-.5 if i else 1-2**-.5
        assert abs(joint["mean_T"][i]-exact)<1e-8 and abs(left-exact)<3e-6
    probes = json.loads('[{"id":"center","abs_error_T":0.001,"response":{"source":"synthetic","rows":[[500,0],[501,1],[502,0]]}},{"id":"left","abs_error_T":0.001,"response":{"source":"left","rows":[[500,1],[501,1]]}},{"id":"half","abs_error_T":0.001,"response":{"source":"synthetic","rows":[[500,1],[500.5,1]]}}]')
    center,left,quarter = run_case(dict(paired,probes=probes))["result"]["prospective"]
    assert .4142<center["pair"]["separation"]<=center["upper"]<.41422
    assert .001999<left["pair"]["separation"]<=left["upper"]<.002001
    x,y = quarter["pair"]["predicted_T"]
    assert abs(x-y)>.17
    # A different pair gives exactly the same quarter-band reading.
    c = (1-.25*.25-.1*.75)/.65
    spans = [(.125,.375),(.7,.8),(c-.325,c+.325)]
    assert abs(sum(b-a for a,b in spans)-1)<1e-12
    assert abs(sum((b*b-a*a)/2 for a,b in spans)-1)<1e-12
    assert abs(sum(max(0,min(.5,b)-a) for a,b in spans)-.25)<1e-12
    assert abs(sum(max(0,min(1,b)-a) for a,b in spans)-.35)<1e-12
    assert quarter["upper"]>=.3-1e-12
    print("Prospective spectral readings",center,left,quarter)
    print("Response witnesses",result,joint["spectra"])

spectrum_controls()
response = slit["readings"][0]["response"]
response["calibration"] = dict(source="synthetic", offset_radius_nm=.004, unknown_fraction=.1)
wide = run_case(slit)["result"]
assert .80966 < wide["mean_T"][1] < .80967

retarder = by_name["jonesfit"]
assert retarder["status"] == "passive_cover"
assert retarder["singular_range"][0] < .8 < retarder["singular_range"][1]
wrong_gauge = examples["jonesfit"]
wrong_gauge["observations"][1]["scale_W"] = [-2e-12, 0]
assert run_case(wrong_gauge)["result"]["status"] == "holdout_mismatch"

cutoff = by_name["fiberband"]["bands"]
assert [b["status"] for b in cutoff] == [
    "higher_modes", "unresolved", "mixed", "unresolved", "single_mode"]
assert 1547.20 < cutoff[2]["wavelength_nm"][0] < 1547.21
assert 1552.80 < cutoff[2]["wavelength_nm"][1] < 1552.81
triple = {"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,32],"cells":[{"ijk":[0,0,0],"n":[1.8,0.08]},{"ijk":[1,0,1],"n":[2,0.1]},{"ijk":[0,1,1],"n":[1.3,0.06]}],"polarization":[[1,0],[0,1]],"heat":{"source":"synthetic","irradiance_W_m2":1000000}}
heated = run_case(dict(triple, basis=True))["result"]["heat"]
assert heated["status"] == "computed"
assert abs(heated["power_W"] - 24.587093e-12) < 1e-18
assert heated["cells"][0]["interference_W"] < -1.5e-15
assert abs(sum(c["density_W_m3"]*c["volume_m3"] for c in heated["cells"])
           - heated["power_W"]) < 1e-24
static = run_case(dict(task="crossed", wavelength_nm=600, period_nm=4, thickness_nm=90,
                    harmonics=1, indices=[[1,3,1],[1,3,3],[1,1,1]],
                    static_cell=dict(subdivisions=8)))["result"]["static_cell"]
assert static["graded"]["width"] < .006 < static["uniform"]["width"]

# Import two calibrated detector profiles, preserving the same dark in
# each sample/reference pair. This is a bound on means, not shot noise.
from os_photonics.slits import read_slits
from tempfile import TemporaryDirectory

folder = Path(__file__).resolve().parents[1]/"examples"
opts = dict(source="synthetic doublet", specimen="plate", instrument="slit",
            matched=True, kind="synthetic", wavelength_unit="um")
rates = folder/"paired_rates.csv"
profiles = folder/"slit_weights.csv"
imported = read_slits(rates, profiles, **opts)
assert len(imported["import_evidence"]["rates_sha256"]) == 64
low, high = run_case(imported)["result"]["mean_T"]
assert abs(low-(4*19890/99900-3*25110/100100)) < 1e-8
assert abs(high-(4*20110/100100-3*24890/99900)) < 1e-8
with TemporaryDirectory() as tmp:
    bad = Path(tmp)/"invalid.csv"
    for before, after in [("false", "true"), ("101000", "1100"), ("mixed,50", "mixed,47")]:
        bad.write_text(rates.read_text(encoding="utf8").replace(before, after), encoding="utf8")
        try:
            read_slits(bad, profiles, **opts)
        except ValueError:
            continue
        raise AssertionError("invalid slit experiment accepted")

beat = by_name["fiberbeat"]
assert abs(beat["forward_W"]-2) < 1e-12
assert abs(beat["pairs"][2]["beat_length_nm"]-3648.406075) < .001
for plane, watts in zip(beat["samples"], [.94240936, .58640486]):
    assert abs(plane["sector_net_W"]-watts) < 1e-6

exposure = by_name["piston"]
assert exposure["expected_e"] == [500000, 500000]
assert abs(exposure["rms_nm"]-91.365680099) < 1e-8

small_na = by_name["crossedlines"]
assert abs(small_na["collected_W"]*1e6-2.648) < .001
wide_case = run_case({"task":"examples"})["crossedlines"]
wide_case["receiver"]["na"] = .10
wide_na = run_case(wide_case)["result"]
assert abs(wide_na["collected_W"]*1e6-8.028) < .001
assert abs(small_na["by_line"][1]["detected_W"]-wide_na["by_line"][1]["detected_W"]) < 1e-12

planes = by_name["fiberspectrum"]["samples"]
assert abs(planes[1]["sector_net_W"]-.82489922) < 1e-6
assert abs(planes[1]["monochromatic_W"]-.89183254) < 1e-6
assert planes[2]["status"] == "unresolved" and planes[2]["sector_net_W"] is None

moving = run_case({"task":"examples"})["piston"]
moving.update(interpolation="bounded_acceleration", history_s_nm=[[0,0],[1,0]],
              theta_rad=1.5707963267948966,
              motion_bound=dict(source="synthetic", acceleration_nm_s2=12, sample_error_nm=0))
uncertain = run_case(moving)["result"]
lo, hi = uncertain["expected_e"][0]
assert 490073 < lo < 490075 and 509925 < hi < 509927

# Compare the installed manual with the same revision in the checkout.
original_examples = run_case({"task":"examples"})
manuals = run_case([dict(task="guide", model=name) for name in catalog])
for page in manuals:
    name = page["model"]
    original = Path(__file__).resolve().parents[1] / catalog[name]["guide"]
    assert page["markdown"] == original.read_text(encoding="utf8"), name
    assert page["example"] == original_examples[name], name
manual = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics"],
                                 input='{"task":"guide","model":"piston"}', text=True)
assert "运动镜面" in json.loads(manual)["markdown"]

bands = by_name["fringes"]["regions_nm"]
assert len(bands) == 1 and 449.84 < bands[0][0] < 450 < bands[0][1] < 450.16
one = run_case({"task":"examples"})["fringes"]
one["channels"].pop()
assert len(run_case(one)["result"]["regions_nm"]) == 6

bounds = by_name["fiberbounds"]
a, b = bounds["interval_W"]
assert abs(a-.47837803) < 1e-6 and abs(b-.78773225) < 1e-6
assert abs(bounds["incoherent_W"]-(a+b)/2) < 1e-8

# A finite spectrum reaches the selected order despite a closed center.
import math
rho, tilt = math.hypot(.64,.62), math.radians(86)
spectral = run_case({"task":"examples"})["crossedlines"]
del spectral["lines"]
spectral.update(receiver=dict(axis=[.64*math.sin(tilt)/rho,.62*math.sin(tilt)/rho,math.cos(tilt)],
                             na=math.sin(math.radians(4.5))),
                spectrum_W_nm=[[620, .00005],[640, .00005]], atol_W=1e-9, panels=2)
received = run_case(spectral)["result"]
assert abs(received["detected_W"]*1e6-1.433788) < 1e-5
assert received["detector_error_W"] < 1e-9 < received["error_W"]

# Repeatable motion contributes a signed complex factor to phase steps.
fr = run_case({"task":"examples"})["fringes"]
fr["range_nm"] = [-140,140]
line = fr["channels"][0]
fr["channels"] = [line]
for step in line["frames"]:
    step.update(error_W=1e-13, balanced_W=-.0802061*2e-9*math.cos(
        4*math.pi*30/600-step["phase_rad"]))
assert run_case(fr)["result"]["regions_nm"][0][1] < -119
amplitude = 600/math.sqrt(24)
line["motion"] = dict(source="synthetic", repeated=True, frame=fr["frame"], positive="away",
    clock="trigger", window_s=[0,1], interpolation="bounded_acceleration",
    history_s_nm=[[i/128, amplitude*math.sin(2*math.pi*i/128)] for i in range(129)],
    motion_bound=dict(source="analytic", acceleration_nm_s2=amplitude*(2*math.pi)**2, sample_error_nm=0))
a,b = run_case(fr)["result"]["regions_nm"][0]
assert 29.55 < a < 30 < b < 30.45
line["motion"]["motion_bound"]["sample_error_nm"] = 5
assert run_case(fr)["result"]["status"] == "unresolved"

# Independent single-layer Airy amplitudes at the interpolated temperature.
import cmath
thermal = json.loads((Path(__file__).resolve().parents[1]/"examples"/"thermal_planes.json").read_text())
state = run_case(thermal)["result"]["samples"][2]
n = 1.6+.02j
phase = cmath.exp(2j*math.pi*n*100/500)
front, rear = (1-n)/(1+n), (n-1.5)/(n+1.5)
denominator = 1+front*rear*phase**2
r = (front+rear*phase**2)/denominator
t = (1+front)*(1+rear)*phase/denominator
assert abs(complex(*state["reference_r"])-r) < 1e-12
assert abs(state["response"]["A"]-(1-abs(r)**2-1.5*abs(t)**2)) < 1e-12

aligned = by_name["porttrack"]
assert aligned["status"] == "matched" and aligned["S"] == [[[1,0]]]

orders = by_name["crossedports"]
assert len(orders["ports"]) == 36
assert orders["reciprocity_error"] < 1e-8 and abs(orders["outgoing_W"]*1e12-200) < 1e-5
index = next(i for i, port in enumerate(orders["ports"])
             if port["side"] == "rear" and port["m"] == port["n"] == 0 and port["polarization"] == "s")
coherent = abs(complex(*orders["outgoing"][index]))**2
independent = sum(abs(complex(*v)*complex(*z))**2 for v,z in zip(orders["incoming"], orders["S"][index]))
assert abs(coherent*1e12-75.248) < .002 and abs(independent*1e12-77.368) < .002

corner = json.loads('{"task":"thermalloop","source":"synthetic opaque absorber","stack":{"wavelength_nm":532,"polarization":"s","substrate_n":1,"layers":[{"thermal_index":{"kind":"synthetic","source":"corner","planes":[{"temperature_K":300,"material":[1,2]},{"temperature_K":310,"material":[1,2]},{"temperature_K":314,"material":[1,0.6]}]},"thickness_nm":1000000,"expansion_per_K":0}]},"reference_K":300,"valid_K":[300,314],"bath_K":300,"conductance_W_K":0.001,"capacity_J_K":0.001,"power_W":0.02,"intervals":32,"margin_W_K":1e-7}')
node = run_case(corner)["result"]["equilibria"][0]
assert node["stability"] == "one_sided" and node["temperature_K"] == 310

cube = by_name["cubewave"]
assert abs(cube["absorption_nm2"]-57.18160547) < 1e-6
assert not cube["diagnostics"]["grid_refinement_verified"]
heated = dict(original_examples["voxelheat"],device=original_examples["cubewave"],
              axes_bench=[[0,1,0],[-1,0,0],[0,0,1]])
mapped = run_case(heated)["result"]
assert mapped["status"] == "projected" and abs(mapped["heat"]["total_W"]*1e12-57.18160547) < 1e-6
assert abs(mapped["volume"]["centroid_m"][1]-20e-9) < 1e-20

spectral_hold = json.loads((Path(__file__).resolve().parents[1]/"examples"/"thermal_lines.json").read_text())
mix, single = [item["result"] for item in run_case([spectral_hold,dict(spectral_hold,lines=[[532,1]])])]
assert mix["equilibria"][0]["stability"] == "stable"
assert single["equilibria"][0]["stability"] == "unstable"
assert mix["transient"]["history"][-1]["temperature_K"] < 310.01 < single["transient"]["history"][-1]["temperature_K"]

coherent_pixel = by_name["cubereceiver"]
assert coherent_pixel["status"] == "computed"
assert abs(coherent_pixel["solid_angle_sr"]-.225533706725) < 1e-10
assert abs(coherent_pixel["beat_W"]*1e15+5.73367119) < 1e-6
assert abs(coherent_pixel["plus_W"]-coherent_pixel["minus_W"]-coherent_pixel["beat_W"]) < 1e-26

far = by_name["crossedgap"]
assert far["error_frobenius"] < 2e-5
cutoff = original_examples["crossedgap"]
cutoff["device"]["period_nm"] = 595
near = run_case(cutoff)["result"]
assert near["error_frobenius"] > .8

transfer = by_name["portmesh"]
assert abs(transfer["residual"]["net_W"] - .00004830814746) < 1e-12
assert abs(transfer["launch"]["forward_W"] - .001391882824) < 1e-10
assert abs(transfer["launch"]["residual_net_W"] - .000002148503) < 1e-10
phase_cube = dict(task="cubewave",basis="incident",wavelength_nm=532,pitch_nm=120,
                  cells=[dict(ijk=[0,0,0],n=[1,1e-6])])
weak, shell = [o["result"] for o in run_case([phase_cube,dict(cutoff,evanescent_min=.1)])]
assert abs(weak["absorption_nm2"]/.04081708349927-1) < 1e-6
assert len(shell["evanescent"]["retained"]) == 4
assert 4e-7 < shell["evanescent"]["error_frobenius"] < 5e-7

spacer = dict(task="delay",wavelength_nm=600,polarization="s",substrate_n=1,
              layers=[dict(n=1,thickness_nm=6_000_000)])
wrapped, direct = [x["result"] for x in run_case([spacer,dict(spacer,method="local")])]
assert abs(wrapped["t"]["gd_fs"]) < 1e-6
assert abs(direct["t"]["gd_fs"]-6e6/299.792458) < 1e-8
assert direct["r"]["gd_fs"] is None and direct["t"]["gdd_fs2"] == 0


# A chirped continuous Gaussian sampled over a fixed bandwidth.
def pulse_centroid(n, chirp):
    offset = [(j-n//2)*1.2/n for j in range(n)]
    amplitudes = [[1e-8*math.exp(-.25*(x/.075)**2)*f(chirp*x*x/2)
                   for f in (math.cos,math.sin)] for x in offset]
    query = dict(task="pulse",omega0_rad_fs=3,domega_rad_fs=1.2/n,amplitudes=amplitudes,
                 spectral_moment=dict(source="synthetic quadratic",incident_gd_fs=[chirp*x for x in offset],
                                      incident_log_amplitude_slope_fs=[-x/(2*.075**2) for x in offset]),
                 stack=dict(polarization="s",substrate_n=1,layers=[dict(n=3.5,thickness_nm=350)]))
    result = run_case(query)["result"]
    t = result["transmitted"]
    direct = sum(x*p for x,p in zip(result["time_fs"],t["power_W_m"]))*result["dt_fs"]*1e-15/t["energy_J_m"]
    duration = result["centroid"]["transmitted"]["duration"]
    if n == 512:
        width = math.sqrt(sum((x-direct)**2*p for x,p in zip(result["time_fs"],t["power_W_m"]))
                          *result["dt_fs"]*1e-15/t["energy_J_m"])
        assert abs(width-duration["rms_fs"]) < 1e-6
    return result["centroid"]["transmitted"],direct


short,wrapped_mean = pulse_centroid(32,2400)
long,time_mean = pulse_centroid(512,2400)
reverse,reverse_mean = pulse_centroid(512,-2400)
assert not short["outside_period"] and wrapped_mean < -15
assert abs(short["centroid_fs"]-long["centroid_fs"])<1e-5
assert abs(time_mean-long["centroid_fs"])<1e-6
assert abs(reverse_mean-reverse["centroid_fs"])<1e-6
assert abs(long["propagation_fs"]-reverse["propagation_fs"])<1e-10
assert abs(long["reshaping_fs"]+reverse["reshaping_fs"])<1e-10
assert 44.35 < time_mean < 44.37
print("Chirped centroid fs",wrapped_mean,time_mean,long)

gates = dict(omega0_rad_fs=3,domega_rad_fs=math.pi/20,gates_fs=[[-5,5],[0,10]])
o,z = [1,0],[0,0]
scalar,polarized = [r["result"]["transmitted"]["gates"] for r in run_case([
    dict(gates,task="pulse",stack=dict(substrate_n=1,polarization="s"),amplitudes=[o,z,o]),
    dict(gates,task="polarpulse",stack=dict(substrate_n=1,layers=[]),solver="anisotropic",
         amplitudes=[[o,z],[z,z],[z,o]])])]
assert abs(scalar[0]["energy_J_m"]-.5-1/math.pi)<1e-12
assert abs(polarized[1]["stokes_J_m"][3]-1/math.pi)<1e-12

clocked = dict(original_examples["piston"],window_s=[.125,.375],history_s_nm=[[0,0],[1,316.5]],
               clock_offset=dict(source="synthetic alignment",range_s=[-.125,.625]))
aligned = run_case(clocked)["result"]
assert abs(aligned["fractions"][0][0]-(.5-math.sqrt(2)/math.pi))<1e-12
assert abs(aligned["extrema_s"][0]-.25)<1e-12


from math import pi, sin, cos
q = run_case({"task":"examples"})["fringes"]
q["range_nm"] = [-100,100]
for channel in q["channels"]:
    k = 4*pi/channel["wavelength_nm"]
    channel["motion"] = dict(source="synthetic ramp", clock="trigger s",
        frame=q["frame"], positive="away", repeated=True, interpolation="linear",
        history_s_nm=[[0,-30],[1,30]], window_s=[.375,.625],
        clock_offset=dict(source="synthetic alignment",range_s=[-.25,.25]))
    for step in channel["frames"]:
        step["balanced_W"] = 2e-9*sin(k*7.5)/(k*7.5)*cos(k*45-step["phase_rad"])
lo,hi = run_case(q)["result"]["regions_nm"][0]
assert 29.65 < lo < 30 and 60 < hi < 60.35

for channel in q["channels"]:
    del channel["motion"]["clock_offset"]
q["shared_clock"] = dict(source="synthetic alignment",clock="trigger s",range_s=[-.25,.25])
parallel = run_case(q)["result"]
lo,hi = parallel["regions_nm"][0]
assert lo <= 30 and hi >= 60
reverse = q["channels"][1]
reverse["motion"]["history_s_nm"] = [[0,30],[1,-30]]
k = 4*pi/reverse["wavelength_nm"]
for step in reverse["frames"]:
    step["balanced_W"] = 2e-9*sin(k*7.5)/(k*7.5)*cos(k*15-step["phase_rad"])
joint = run_case(q)["result"]
lo,hi = joint["regions_nm"][0]
assert 29.8 < lo <= 30 <= hi < 30.2
assert .247 < joint["offsets_s"][0][0] < .25 <= joint["offsets_s"][0][1]
print("Joint clock",joint["regions_nm"],joint["offsets_s"])

for channel in q["channels"]:
    channel["motion"]["ramp_error"] = dict(source="synthetic",pivot_s=.5,
                                            velocity_nm_s=4,position_nm=2)
wide = run_case(q)["result"]
lo,hi = wide["regions_nm"][0]
assert 26.8 < lo < 27 and 33 < hi < 33.2
print("Ramp uncertainty",wide["regions_nm"],wide["offsets_s"])

# A lossy witness with independent Airy amplitudes, held-out absorption
# and transfer to a different substrate.
import cmath

def witness_power(w, d=110, k=.03):
    n = complex(2,k)
    p = cmath.exp(2j*math.pi*d*n/w)
    r = (1-n)/(1+n)
    R = abs(r*(1-p*p)/(1-r*r*p*p))**2
    T = abs((1-r*r)*p/(1-r*r*p*p))**2
    return dict(R=R,T=T,A=1-R-T)


trial = dict(task="growthcover",method="taylor",layers=[dict(n=[2,.03],range_nm=[20,190])],
             source="synthetic",kind="synthetic",instrument="ideal",witness=dict(substrate_n=1),
             product=dict(substrate_n=1.52,scale_range=[.99,1.01]),resolution_nm=.125,max_boxes=512)
obs = []
for i,key in enumerate("TRAA"):
    w = 530 if i==2 else 600
    row = dict(id=str(i),stage=1,specimen="product" if i==3 else "witness",quantity=key,
               samples=[dict(weight=1,angle_deg=0,polarization="s",wavelength_nm=w)],
               split=["fit","fit","holdout","probe"][i])
    if i!=3:
        row.update(value=witness_power(w)[key],abs_error=.001)
    obs.append(row)
single,dual = [r["result"] for r in run_case([dict(trial,observations=rows)
                                            for rows in ([obs[0],*obs[2:]],obs)])]
assert not dual["predictions"][0]["excluded"]
assert single["predictions"][1]["range"][1]>.10
assert .058 < dual["predictions"][1]["range"][1]<.059
print("Product absorption",single["predictions"],dual["predictions"])

joint = dict(trial,layers=[dict(n=2,range_nm=[20,190])],max_boxes=8192,
             extinction=dict(stage=1,range=[0,.1],resolution=.0002))
blue = dict(obs[2],quantity="T",id="blue",split="fit",value=witness_power(530)["T"])
many,few = [r["result"] for r in run_case([dict(joint,observations=rows)
                                        for rows in (obs,[*obs,blue])])]
for d,k in [(40,.0541),(110,.03),(190,.0144)]:
    assert all(abs(witness_power(600,d,k)[key]-witness_power(600)[key])<.001 for key in "RT")
    assert any(b["range_nm"][0][0]<=d<=b["range_nm"][0][1] and
               b["k_range"][0]<=k<=b["k_range"][1] for b in many["boxes"])
    assert (abs(witness_power(530,d,k)["T"]-blue["value"])<.001)==(d==110)
assert few["boxes"] and all(109<b["range_nm"][0][0]<=b["range_nm"][0][1]<111 for b in few["boxes"])
assert not few["predictions"][0]["excluded"]
print("Joint extinction",many["visited"],few["visited"],few["predictions"])

# Full cubes with the same center and sheet depth retain nonzero depth moments.
depth = mapped["projection"]["depth"]
watts = mapped["heat"]["total_W"]
L = 40e-9
assert abs(depth["absolute_W_m"]/watts-L/4)<1e-20
assert depth["signed_W_m"] == 0 and len(depth["columns"]) == 2
area = 2*L**2
# k = 1 W/(m K), cold bottom, insulated sides and top.
bias = depth["second_W_m2"]/(2*L*area)
assert abs(bias-watts*L/area*(3/8-1/3))<1e-15
off = run_case(dict(heated,sheet_z_m=L))["result"]["projection"]["depth"]
assert abs(off["signed_W_m"]/watts+L)<1e-20 and off["absolute_W_m"] == -off["signed_W_m"]
strong = dict(phase_cube,basis="constant",cells=[dict(ijk=[0,0,0],n=[3,.1])],spatial_check=True)
blocked = run_case(dict(heated,device=strong))["result"]
assert blocked["status"] == "optical_unresolved" and blocked["heat"] is None and blocked["volume"] is None
floor = blocked["optical"]["diagnostics"]["spatial"]["estimated_relative_floor"]
assert .096 < floor < .097
print("Sheet mean bias K",bias,"Field floor",floor)

def half_grid(w,h,a):
    return [[[a,0] for _ in range(w)] for _ in range(h)]

partial_port = dict(task="portmesh",source="synthetic half core",wavelength_nm=1000,spacing_nm=250,
                    field_spacing_nm=250,index_grid=[[1.5]*6 for _ in range(4)],
                    fields=dict(Ex_V_m=half_grid(3,5,0),Hy_A_m=half_grid(3,5,0),
                                Ey_V_m=half_grid(4,4,1e7),Hx_A_m=half_grid(4,4,-4e4)),
                    coverage=dict(center_nm=[-375,0],exterior_norm_limit_W=.05,source="synthetic"))
port_bounds = run_case(partial_port)["result"]["coverage"]
assert port_bounds["status"]=="conditional" and .1638<port_bounds["joint_radius_sqrt_W"]<.1639
outputs = [dict(side="rear",m=0,n=0,polarization="s")]
selections = [dict(metric="power"),dict(metric="power",outputs=outputs),dict(metric="amplitude",outputs=outputs)]
choices = run_case([dict(cutoff,gap_nm=50,select=dict(s,tolerance=.005)) for s in selections])
counts = [len(x["result"]["selection"]["chosen"]["retained"]) for x in choices]
assert counts == [0,4,8]
print("Half port",port_bounds["forward_W"],"Gap orders",counts)

shaped = dict(original_examples["piston"],theta_rad=math.pi/2,
              gate=dict(source="synthetic",interpolation="linear",transmission=[0,1,0]))
gated = run_case(shaped)["result"]
assert abs(gated["coherence"][1]-1/math.pi)<1e-12
assert abs(gated["mean_nm"]-633/12)<1e-10
assert abs(sum(gated["expected_e"])-500000)<1e-8
assert abs(gated["expected_e"][0]-250000*(1-1/math.pi))<1e-8
print("Gated piston electrons",gated["expected_e"])

# Positive phase in piston, reference phase subtracted in fringes.
channel = original_examples["fringes"]["channels"][0]
offset = dict(original_examples["fringes"], range_nm=[-20,140])
frames = [dict(f,balanced_W=2e-9*math.sin(f["phase_rad"]-4*math.pi*30/633)/math.pi)
          for f in channel["frames"]]
channel = dict(channel,wavelength_nm=633,frames=frames)
history = dict(source="synthetic triangle",clock="trigger",frame=offset["frame"],positive="away",
               repeated=True,interpolation="linear",window_s=[0,1],history_s_nm=shaped["history_s_nm"])
records = [dict(channel,motion=dict(history,gate=shaped["gate"])),dict(channel,motion=history),channel]
known,flat,ignored = [x["result"] for x in run_case([dict(offset,channels=[c]) for c in records])]
assert flat["status"] == "unresolved"
assert 29.6 < known["regions_nm"][0][0] < 30 < known["regions_nm"][0][1] < 30.4
assert 108.8 < ignored["regions_nm"][0][0] < 109.125 < ignored["regions_nm"][0][1] < 109.5
print("Gated baseline",known["regions_nm"],ignored["regions_nm"])

gates = [dict(shaped["gate"],bounds=[[0,x],[1-x,1],[0,x]]) for x in (.05,.5)]
calibrated = run_case(dict(shaped,gate=gates[0]))["result"]
assert calibrated["total_e"] == [475000,525000]
assert abs(calibrated["coherence_box"][1][0]-.9/math.pi)<1e-10
narrow,ambiguous = [item["result"] for item in run_case([
    dict(offset,channels=[dict(channel,motion=dict(history,gate=g))]) for g in gates])]
assert ambiguous["status"]=="unresolved"
left,right = narrow["regions_nm"][0]
assert left<30<right and right-left<.65
print("Gate calibration",calibrated["coherence_box"],narrow["regions_nm"],ambiguous["status"])

# Nonidentical exposure histories. A null step still constrains the DC offset.
step_frames = []
for f,d,h,c in zip(channel["frames"],[0,75,150,-75],[0,75,150,0],[1,2/math.pi,0,1]):
    step_motion = dict(source="synthetic",frame=offset["frame"],clock="trigger",positive="away",
                       history_s_nm=[[0,d-h],[1,d+h]],interpolation="linear",window_s=[0,1])
    step_frames.append(dict(f,motion=step_motion,phase_rad=0,
                            balanced_W=1e-10+1.6e-9*c*math.cos(math.pi*(30+d)/150)))
result = run_case(dict(offset,channels=[dict(channel,wavelength_nm=600,frames=step_frames)]))["result"]
a,b = result["regions_nm"][0]
assert 29.8<a<30<b<30.2
print("Step motion",result["regions_nm"])

drifting = dict(task="phasefit",source="synthetic",stationary=True,cross_limit_W=1e-9,
                offset_drift=dict(source="calibration",clock="exposure",range_W_s=[0,5e-10]),
                frames=[dict(time_s=i,phase_rad=t,balanced_W=v*1e-9,saturated=False,
                             error_W=1e-12,phase_error_rad=0)
                        for i,(t,v) in enumerate(zip([0,math.pi/2,math.pi,0],[1.3,.9,-.3,2.5]))])
first = dict(drifting,frames=drifting["frames"][:3])
stationary_bias = {k:v for k,v in first.items() if k!="offset_drift"}
wrong,wide,anchored = [x["result"] for x in run_case([stationary_bias,first,drifting])]
truth = math.atan(1/3)
assert wrong["phase_rad"][0]>.46
for result in (wide,anchored):
    assert result["phase_rad"][0]<truth<result["phase_rad"][1]
assert anchored["phase_rad"][1]-anchored["phase_rad"][0]<.0031
print("Common offset slope",wrong["phase_rad"],wide["phase_rad"],anchored["phase_rad"])

receiver = by_name["modeexposure"]
assert receiver["expected_e"] == [375000,375000]
assert abs(receiver["temporal_variance"]-.5)<1e-10
assert receiver["area_expected_e"] == [500000,500000]
print("Moving pupil",receiver["expected_e"],receiver["rejected_e"])

model = original_examples["modeexposure"]
cal = dict(source="synthetic",acceleration_nm_s2=0,sample_error_nm=0)
shared = run_case(dict(model,interpolation="bounded_acceleration",
                    common_bound=dict(cal,sample_error_nm=25),
                    zones=[dict(z,z_nm=[0,0,0],motion_bound=cal) for z in model["zones"]]))["result"]
assert shared["coupled"] == [1,1] and shared["rejected_e"] == [0,0]
assert shared["fractions"][0][0] < .27 and shared["fractions"][0][1] > .73
print("Common motion",shared["coupled"],shared["fractions"][0])

partial = run_case(dict(model,theta_rad=0,zones=[dict(id="known",weight=1,z_nm=[0,0,0])],
                     coverage=dict(source="synthetic",minimum_weight=.8)))["result"]
assert .359999 < partial["coupled"][0] <= .36
assert partial["fractions"][1][0]==0 and .04<=partial["fractions"][1][1]<.040001
print("Partial mode",partial["coupled"],partial["fractions"][1])

# Uniform triangle, one vertex at pi. Phase density 2(1-t), t in [0,1].
from math import pi
face = by_name["phaseface"]
real, imag = face["modes"][0]["amplitude"]
assert abs(real-4/pi**2)<1e-12 and abs(imag-2/pi)<1e-12
assert abs(face["unselected_power"]+sum(m["power"] for m in face["modes"])-1)<1e-12
print("Triangle phase", real, imag)

motion = {"receiver_uv":{"vertices":[[0,0],[1,0],[1,1],[0,1],[0.4,0.6]],"triangles":[[0,1,4],[1,2,4],[2,3,4],[3,0,4]]},"wavelength_nm":633,"opd_nm":[[0,0,0,0,0],[-633,633,633,-633,-126.59999999999997]],"orders":[[0,0]],"source":"synthetic","exposure":{"times_s":[0,2],"window_s":[0,2],"clock":"synthetic","theta_rad":0,"rate_e_s":1000,"interpolation":"linear"}}
motion["task"] = "phaseface"
motion["exposure"]["window_s"] = [1,2]
tilt = run_case(motion)["result"]["modes"][0]
assert abs(tilt["mean_power"]-.0235580030935)<1e-10
assert tilt["expected_e"][0]<tilt["expected_e"][1]
assert abs(sum(tilt["expected_e"])+tilt["rejected_e"]-1000)<1e-9
print("Tilt second lobe",tilt)

twist = {"receiver_uv":{"vertices":[[0,0],[1,0],[1,1],[0,1]],"cells":[[0,1,2,3]]},"wavelength_nm":633,"opd_nm":[[0,0,0,0],[0,0,12,0]],"orders":[[0,0]],"source":"synthetic","exposure":{"times_s":[0,2],"window_s":[0,2],"clock":"synthetic","theta_rad":0,"rate_e_s":1000,"interpolation":"linear"}}
twist["task"] = "phaseface"
twisted = run_case(twist)["result"]["modes"][0]
assert abs(twisted["mean_amplitude"][1]-.01488466473903)<1e-12
assert abs(twisted["mean_power"]-.99977015398737)<1e-12

weighted_case = {"receiver_uv":{"vertices":[[0,0],[1,0],[1,1],[0,1]],"cells":[[0,1,2,3]],"intensity":[0,1,1,0]},"wavelength_nm":633,"opd_nm":[[0,0,0,0],[0,12,12,0],[0,-12,-12,0]],"orders":[[0,0]],"source":"synthetic","exposure":{"times_s":[0,0.001,0.003],"window_s":[0.0005,0.002],"clock":"synthetic","theta_rad":1.5707963267948966,"rate_e_s":1000000,"interpolation":"linear"}}
weighted_case["task"] = "phaseface"
second_sensor = run_case(weighted_case)["result"]["modes"][0]
assert abs(second_sensor["expected_e"][0]-715.162994723038)<1e-8
print("Weighted rectangular receiver",second_sensor)

walk = run_case({"task":"examples"})["walkoff"]
slit = run_case(dict(walk,slit_nm=[-150000,150000]))["result"]
assert abs(slit["reflection"]["slit"]["passed"]-.06281624237677)<1e-11
assert abs(slit["transmission"]["slit"]["passed"]-.00426966605182)<1e-11
print("Finite slit",slit["reflection"]["slit"],slit["transmission"]["slit"])

flux = run_case(dict(walk,slit_nm=[-150000,150000],angular_samples=128))["result"]["angular"]
assert flux["status"] == "sampled" and abs(flux["slit_T"]-.004269727507)<1e-10
print("Slit normal flux",flux["slit_R"],flux["slit_T"],flux["change"])



def channel(side):
    return dict(side=side, m=0, n=0, polarization="s")

pair = dict(inputs=[dict(channel(side), power_W=5e-4) for side in ("front", "rear")],
            coherence=[0, 0], radius=1)
request = dict(task="crossedgap", source="synthetic", gap_nm=50, atol=0.001,
               device=dict(wavelength_nm=600, period_nm=595, layers=[
                   dict(indices=[[2, 1], [1, 1]], thickness_nm=70),
                   dict(indices=[[1, 2], [1, 1]], thickness_nm=70)]),
               select=dict(metric="pair_power", outputs=[channel("rear")],
                           pair=pair, tolerance=0.005))

strip = dict(partial_port,fields=dict(Ex_V_m=half_grid(1,5,0),Hy_A_m=half_grid(1,5,0),
                                    Ey_V_m=half_grid(2,4,1e7),Hx_A_m=half_grid(2,4,-4e4)),
             coverage=dict(center_nm=[-125,0],center_error_nm=[375,0],
                           exterior_norm_limit_W=.001,source="synthetic strip"))
octants = {"device":{"task":"cubewave","wavelength_nm":532,"pitch_nm":40,"origin_nm":[20,20,20],"cells":[{"ijk":[0,0,0],"n":[1.8,0.07]},{"ijk":[0,0,1],"n":[1.8,0.07]}],"refine_ijk":[[0,0,1]]},"source":"synthetic","irradiance_W_m2":10000000,"origin_m":[0,0,0],"axes_bench":[[1,0,0],[0,1,0],[0,0,1]],"task":"voxelheat"}
octants["octant_heat"] = True
pair_result, strip_result, thermal_result = [r["result"] for r in run_case([request,strip,octants])]
trials = pair_result["selection"]["trials"]
assert trials[0]["worst_W"]>.00047
assert any(t["retained_count"]==4 and 3e-6<t["worst_W"]<4e-6 for t in trials)
peak = strip_result["coverage"]["registration"]["forward"]["max_measured_W"][0]
assert abs(peak["value"]-.0166702532)<1e-9 and peak["center_nm"]==[0,0]
assert len(thermal_result["volume"]["power_W"])==16
assert thermal_result["diagnostics"]["heat_pitch_nm"]==20
print("Coherence and registration",trials[0]["worst_W"],peak)

pair_slit = run_case({"task":"walkoff","source":"synthetic plate","stack":{"wavelength_nm":532,"polarization":"s","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":128,"slit_pair":{"source":"synthetic","offset_nm":300000,"fraction":0.5,"mu":[0,0],"radius":1}})["result"]["angular"]
assert pair_slit["status"]=="sampled"
lo,hi = pair_slit["pair"]["transmission"]["range"]
assert .23217<lo<.23219 and .44895<hi<.44898
print("Coherent slit ratio",lo,hi)

calibrated_pair = {"task":"walkoff","source":"synthetic plate","stack":{"wavelength_nm":532,"polarization":"s","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":128,"slit_pair":{"source":"synthetic","offset_nm":300000,"fraction":0.5,"mu":[0,0],"radius":1}}
calibrated_pair["slit_pair"]["reference"] = dict(source="synthetic",range=[.99,1.01])
bounded = run_case(calibrated_pair)["result"]["angular"]["pair"]["transmission"]["range"]
assert .4048<bounded[0]<bounded[1]<.4078
print("Reference-constrained slit ratio",bounded)

goal_case = {"task":"cubewave","wavelength_nm":532,"pitch_nm":80,"cells":[{"ijk":[0,0,0],"n":[3,0.1]},{"ijk":[1,0,0],"n":[1.3,0.02]}],"spatial_check":True,"absorption_goal":True}
goal_screen = run_case(goal_case)["result"]["diagnostics"]["spatial"]
assert abs(goal_screen["goal"]["delta_nm2"] - 180.69811) < 1e-4
assert abs(goal_screen["goal"]["closure_nm2"]) < 1e-8
print("Absorption work nm2", [c["absorption_work_nm2"] for c in goal_screen["cells"]])

receiver_check = {"task":"cubereceiver","mode_goal":True,"device":{"task":"cubewave","wavelength_nm":532,"pitch_nm":80,"cells":[{"ijk":[0,0,0],"n":[3,0.1]},{"ijk":[1,0,0],"n":[1.3,0.02]}],"spatial_check":True,"absorption_goal":False},"axis":[0,0.6,0.8],"x_axis":[1,0,0],"distance_m":0.001,"size_m":[0.0006,0.0004],"irradiance_W_m2":1000,"reference_W":1e-12,"analyzer":[[0.6,0],[0,0.8]],"nodes":6,"reference_phase_rad":0.7}
mode_change = run_case(receiver_check)["result"]["mode_goal"]
assert mode_change["resolved"] and abs(mode_change["beat_change_W"]*1e15+26.4309)<.001
print("Receiver grid change",mode_change["change_sqrt_W"],mode_change["beat_change_W"])

# Matched circular eigenmode. Its first-order loss is 4 pi k d/lambda.
weak = json.loads('{"task":"oblique","wavelength_nm":600,"substrate_n":1,"layers":[{"bias_axis":[0,0,1],"n_plus":[1,1e-20],"n_minus":1.7,"n_parallel":1.6,"thickness_nm":600}],"excitation":{"source":"synthetic","fields":true,"intervals":16,"jones":[[0.7071067811865476,0],[0,0.7071067811865476]]}}')
profile = run_case(weak)["result"]["profile"]["layers"][0]
target = 4*3.141592653589793e-20
assert abs(profile["integrated"]/target-1)<1e-10
assert min(v["absorption_per_nm"] for v in profile["planes"])>0
print("Weak circular volume and flux",profile["integrated"],profile["A"])
weak["layers"][0]["n_plus"] = 1
weak["angle_deg"] = 37
lossless = run_case(weak)["result"]["profile"]["layers"][0]
assert all(v["absorption_per_nm"]==0 for v in lossless["planes"])

weak["angle_deg"] = 0
weak["layers"] = [dict(axis=[1,0,0], n_o=[2,1e-20], n_e=[2,1e-20], thickness_nm=2400)]
weak["excitation"].update(integral=True, intervals=4)
aliased = run_case(weak)["result"]["profile"]["layers"][0]
assert abs(aliased["volume_A"]/(5*target)-1)<1e-10
assert abs(aliased["depth_change"])<1e-10*target
assert abs(aliased["integrated"]/aliased["volume_A"]-1.6)<1e-10
print("Crystal standing wave",aliased["volume_A"],aliased["integrated"])
tilt = json.loads('{"task":"oblique","wavelength_nm":600,"substrate_n":1,"layers":[{"bias_axis":[1,2,-3],"n_plus":[1.6,0.01],"n_minus":[1.5,0.04],"n_parallel":1.55,"thickness_nm":1425},{"axis":[1,-3,2],"n_e":1.5,"n_o":[1.6,0.05],"thickness_nm":500}],"excitation":{"source":"synthetic","fields":true,"intervals":16,"jones":[[0.7071067811865476,0],[0,0.7071067811865476]],"integral":true},"angle_deg":43}')
for n in (4,64):
    tilt["excitation"]["intervals"] = n
    rows = run_case(tilt)["result"]["profile"]["layers"]
    assert max(abs(row["volume_A"]-row["A"]) for row in rows)<1e-10
    assert all(len(row["panel_A"])==n and min(row["panel_A"])>0 for row in rows)

grid_heat = json.loads('{"task":"crystalheat","stack":{"layers":[{"bias_axis":[1,2,-3],"n_plus":[1.6,0.01],"n_minus":[1.5,0.04],"n_parallel":1.55,"thickness_nm":1425},{"axis":[1,-3,2],"n_e":1.5,"n_o":[1.6,0.05],"thickness_nm":500}],"substrate_n":1},"source":"synthetic","orders":[{"m":1,"normal_W_m2":100000000,"jones":[[0.7071067811865476,0],[0,0.7071067811865476]]}],"volume":{"center_m":[0,0,0],"shape":[2,8],"length_y_m":0.001,"loss_atol":1e-8},"period_nm":879.767511383775,"wavelength_nm":600,"integral":true,"intervals":4}')
coarse = run_case(grid_heat)["result"]["volume"]
grid_heat["intervals"] = 64
fine = run_case(grid_heat)["result"]["volume"]
assert fine["status"] == "mapped" and abs(fine["mapping_error_W"])<1e-14
assert abs(fine["total_W"]-coarse["total_W"])<1e-13
assert abs(fine["centroid_z_m"]-coarse["centroid_z_m"])<1e-16
assert 8e-9<coarse["shift_z_m"]<9e-9 and 4e-9<fine["shift_z_m"]<5e-9
grid_heat.update(integral=False,intervals=256)
grid_heat["volume"]["loss_atol"] = 1e-5
ref = run_case(grid_heat)["result"]["volume"]
assert abs(fine["centroid_z_m"]-ref["centroid_z_m"])<3e-15
assert abs(fine["total_W"]-ref["total_W"])<2e-9
print("Crystal volume W, centroid and shift m",fine["total_W"],fine["centroid_z_m"],fine["shift_z_m"])

grid_heat.update(integral=True,intervals=4)
grid_heat["volume"]["shape"] = [8,1]
grid_heat["orders"].append(dict(m=0,normal_W_m2=7e7,jones=[[1,0],[0,0]]))
stripe = run_case(grid_heat)["result"]["volume"]
x = stripe["power_W"]
assert min(x)<.007 and max(x)>.017
grid_heat["orders"][-1]["jones"][0][0] = -1
reverse = run_case(grid_heat)["result"]["volume"]
assert max(abs(v-x[(i+4)%8]) for i,v in enumerate(reverse["power_W"]))<1e-13
assert abs(stripe["total_W"]-reverse["total_W"])<1e-14
grid_heat.update(integral=False,intervals=256)
control = run_case(grid_heat)["result"]["volume"]
assert max(abs(a-b) for a,b in zip(control["power_W"],reverse["power_W"]))<3e-10
print("Integrated interference W",stripe["total_W"],min(x),max(x))



def receiver_controls():
    device = dict(wavelength_nm=600, period_nm=595, layers=[
        dict(indices=[[2, 1], [1, 1]], thickness_nm=70),
        dict(indices=[[1, 2], [1, 1]], thickness_nm=70, shift_x_nm=60)])
    rear = dict(side="rear", m=0, n=0, polarization="s")
    inputs = [dict(rear, side=s, power_W=0.0005) for s in ("front", "rear")]
    select = dict(metric="pair_power", outputs=[rear], tolerance=0.005,
                  pair=dict(inputs=inputs, coherence=[0, 0.6], radius=0.4),
                  drift=dict(half_span_nm=[80, 20], panels=1, atol_W=1e-7))
    request = dict(task="crossedgap", source="synthetic", device=device,
                   gap_nm=50, atol=0.001, select=select)
    s = run_case(request)["result"]["selection"]
    d = s["drift"]

    assert abs(d["mean"]["nominal_W"]-377.157e-6)<1e-9
    assert d["frozen"]["worst_W"]>25e-6 and d["std_W"]>35e-6
    print("Continuous grating drift",d["mean"]["nominal_W"],d["std_W"],d["frozen"]["worst_W"])

    import cmath, math


    ey = [cmath.exp(2j * math.pi * j / 5) - 0.8 for j in range(5)]
    case = dict(task="waves", wavelength_nm=600, dx_nm=150, dy_nm=200, z_nm=0,
                ex=[[[0, 0]] * 5], ey=[[[e.real, e.imag] for e in ey]],
                vector_flux=dict(field_unit_v_m=1,
                                 rectangle_nm=dict(center=[0, 0], size=[60, 200])))
    case["vector_flux"]["box_depth_nm"] = 300
    flux = run_case(case)["result"]["vector_flux"]

    box = flux["box"]
    assert max(map(abs,box["closure_w"]))<1e-30
    assert box["outward_w"]["zmin"][0]>0 and box["outward_w"]["zmax"][0]>0
    host = dict(model="sellmeier",source="synthetic",valid_nm=[500,700],terms=[[.75,90000]])
    plane = dict(task="waves",n=host,wavelength_nm=600,z_nm=0,dx_nm=200,dy_nm=200,
                 ex=[[[1,0]]],ey=[[[0,0]]],vector_flux=dict(field_unit_v_m=2,box_depth_nm=300,
                 rectangle_nm=dict(center=[0,0],size=[60,200])))
    trap = dict(plane,dx_nm=140,ex=[[[0,0]]*4],ey=[[[1,0],[-1,0]]*2])
    normal,evanescent = [r["result"]["vector_flux"]["box"] for r in run_case([plane,trap])]
    delay = normal["stored"]["total_j"]/normal["outward_w"]["zmax"][0]
    assert abs(delay*299792458/300e-9-7/(3*2**.5))<1e-11
    assert evanescent["stored"]["total_j"]>0 and abs(evanescent["outward_w"]["zmin"][0])<1e-30
    print("Backflow box W",box["net_w"],box["closure_w"])

receiver_controls()
def beat_controls():
    import math
    case = examples["wavebeat"]
    r = by_name["wavebeat"]
    assert abs(r["closure_J"])<1e-12*r["absolute_scale_J"]
    assert r["final_J"]<r["initial_J"]
    assert r["upper_forward_J"]>r["lower_forward_J"]>1.8*r["incoherent_upper_J"]
    # Independent time-domain quadrature of the two entrance phasors.
    period = 600*606*1e-9/(6*299792458)
    n1,n2 = [(1+.75/(1-90000/w**2))**.5 for w in (600,606)]
    duration = case["window_s"][1]
    fringe = sum(math.cos(2*math.pi*duration*(i+.5)/period/2048) for i in range(2048))/2048
    direct = 2*(n1+n2)/376.730313*4e-14*duration*(1+fringe)
    assert abs(direct/r["lower_forward_J"]-1)<1e-8
    trap = dict(case,dx_nm=140,lines=[dict(row,ex=[[[0,0]]*4],ey=[[[1,0],[-1,0]]*2])
                                     for row in case["lines"]])
    full,short,long = [v["result"] for v in run_case([dict(case,window_s=[0,period]),
                                                       trap,dict(trap,window_s=[0,period])])]
    assert abs(full["upper_forward_J"]/full["incoherent_upper_J"]-1)<1e-12
    assert short["lower_forward_J"]<0 and short["initial_J"]>short["final_J"]
    assert abs(short["closure_J"])<1e-42 and abs(long["lower_forward_J"])<1e-42
    oblique = json.loads('{"task":"wavebeat","source":"synthetic transparent oscillator","clock":"shared t=0","dx_nm":200,"dy_nm":200,"depth_nm":300,"window_s":[0,3e-14],"n":{"model":"sellmeier","source":"synthetic","valid_nm":[500,700],"terms":[[0.75,90000]]},"lines":[{"wavelength_nm":600,"ex":[[[0,0],[0,0],[0,0],[0,0]]],"ey":[[[1,0],[1,0],[1,0],[1,0]]]},{"wavelength_nm":606,"ex":[[[0,0],[0,0],[0,0],[0,0]]],"ey":[[[1,0],[0,1],[-1,0],[0,-1]]]}],"rectangle_nm":{"center":[80,0],"size":[180,200]}}')
    periodic = dict(oblique,rectangle_nm=dict(center=[0,0],size=[800,200]))
    gate,cell = [v["result"] for v in run_case([oblique,periodic])]
    assert gate["side_outward_J"]<0 and abs(gate["closure_J"])<1e-42
    assert abs(cell["upper_forward_J"]-cell["incoherent_upper_J"])<1e-42
    assert abs(cell["side_outward_J"])<1e-42
    # Independent TE flux at the upper face. The oblique second color
    # has spatial phase +2pi*x/800, and its beat advances in time.
    uz = (n2*n2-(606/800)**2)**.5
    angle = 2*math.pi*(80/800+300*(uz/606-n1/600)+duration/(2*period))
    sinc = lambda x: math.sin(x)/x
    fringe = math.cos(angle)*sinc(math.pi*180/800)*sinc(math.pi*duration/period)
    expected = 180*200*1e-18*duration*(n1+uz)*(1+fringe)/(2*376.730313)
    assert abs(expected/gate["upper_forward_J"]-1)<1e-11
    print("Finite beat aperture",gate["walls_J"],gate["closure_J"])
    # Independent Lorentz velocity integral over time and film depth.
    import cmath
    q = examples["filmbeat"]
    partial = by_name["filmbeat"]
    whole,middle,last = [v["result"] for v in run_case([dict(q,window_s=w)
        for w in ([0,period],[0,1e-14],[1e-14,duration])])]
    assert abs(whole["dissipated_J"]-whole["incoherent_J"])<1e-29
    assert partial["deficit_J"]<0<partial["dissipated_J"]
    assert abs(middle["dissipated_J"]+last["dissipated_J"]-partial["dissipated_J"])<1e-29
    assert all(abs(v["closure_J"])<1e-29 for v in (whole,middle,last,partial))
    lines = run_case([dict(task="film",layers=q["layers"],polarization="s",
                          substrate_n=1.52,wavelength_nm=w) for w in (600,606)])
    def velocity(row,w,x):
        field = row["result"]["fields"][0]
        k = 2j*math.pi*complex(*field["q"])/w
        E = complex(*field["forward_left"])*cmath.exp(k*x)
        E += complex(*field["backward_right"])*cmath.exp(k*(3000-x))
        r = 300/w
        return .001**.5*E*r/(1-r*r-.002j*r)
    def weight(i,n):
        return 1 if i==0 or i==n else 4 if i%2 else 2
    amounts = [0.]*8
    for i in range(513):
        a,b = [velocity(row,w,3000*i/512) for row,w in zip(lines,(600,606))]
        for j in range(33):
            v = a+b*cmath.exp(2j*math.pi*j*duration/(32*period))
            term = weight(j,32)*abs(v)**2
            if i<512:
                amounts[i//64] += term*weight(i%64,64)
            if i and i%64==0:
                amounts[i//64-1] += term
    energies = [value*duration*2*math.pi*10*.75*.002/(9*512*32) for value in amounts]
    energy = sum(energies)
    depth = run_case(dict(q,cells_per_layer=8))["result"]
    assert depth["status"]=="balanced" and depth["profile"]["max_error_J"]<1e-29
    cells = depth["profile"]["cells"]
    assert cells[0]["left_J"]<cells[0]["right_J"]
    assert len(cells)==16 and all(row["dissipated_J"]==0 for row in cells[8:])
    assert max(abs(v/row["dissipated_J"]-1) for v,row in zip(energies,cells))<2e-6
    print("Depth gate",cells[0],depth["profile"]["max_error_J"])
    assert abs(energy/partial["dissipated_J"]-1)<1e-6
    for pol in ("s","p"):
        tilted = dict(q,polarization=pol,kx_rad_m=2*math.pi*2e6,
                      incident_n=1.5,cells_per_layer=6,
                      layers=[dict(n=1,thickness_nm=180)]+q["layers"])
        angled,cycle = [v["result"] for v in run_case([tilted,dict(tilted,window_s=[0,period])])]
        assert angled["status"]=="balanced" and angled["profile"]["max_error_J"]<1e-29
        assert angled["interference_J"]>3e-19 and abs(cycle["interference_J"])<1e-29
        assert abs(cycle["dissipated_J"]-cycle["incoherent_J"])<1e-29
        assert angled["layers"][0]["dissipated_J"]==0
        # Integrate tangential E and H directly at the illuminated face.
        responses = run_case([dict(task="film",wavelength_nm=w,angle_deg=angle,
            incident_n=1.5,substrate_n=1.52,layers=tilted["layers"],polarization=pol)
            for w,angle in zip((600,606),angled["angles_deg"])])
        fields = []
        for sample,w in zip(responses,(600,606)):
            r0 = complex(*sample["result"]["r"])
            z = (1.5**2-(w/500)**2)**.5
            adm = z if pol=="s" else 1.5**2/z
            fields.append(((1+r0)*(.001/adm)**.5,(1-r0)*(.001*adm)**.5))
        (e1,h1),(e2,h2) = fields
        phases = [cmath.exp(2j*math.pi*j*duration/(32*period)) for j in range(33)]
        front = duration/96*sum(weight(i,32)*((e1+v*e2)*(h1+v*h2).conjugate()).real
                                for i,v in enumerate(phases))
        assert abs(front-angled["profile"]["cells"][0]["left_J"])<2e-24
        print("Oblique gate",pol,front,angled["interference_J"])
    # A 45 degree vacuum plane wave has equal x and z flux.
    # Integrate the two lateral faces independently over z and t.
    tau = 2*math.pi/period
    alpha = tau/299792458/2**.5
    def wall(x):
        return (.002*duration*3*sinc(tau*duration/2)*sinc(alpha*1.5e-6)
                *math.cos(tau*duration/2-alpha*(1.5e-6+x)))
    expected = wall(.5e-6)-wall(-.5e-6)
    for pol in ("s","p"):
        strip = dict(q,angle_deg=45,polarization=pol,aperture_x_nm=[-500,500],cells_per_layer=4)
        vacuum = dict(strip,layers=[dict(n=1,thickness_nm=3000)],substrate_n=1)
        offset = 10e-6/299792458/2**.5
        moved = dict(strip,aperture_x_nm=[9500,10500],window_s=[offset,offset+duration])
        vac,central,shifted = [v["result"] for v in run_case([vacuum,strip,moved])]
        assert abs(vac["side_outward_J"]/expected-1)<1e-11
        assert abs(vac["side_outward_J"]+vac["deficit_J"])<1e-29
        assert central["side_outward_J"]>1.5e-18
        for name in ("incident_J","transmitted_J","dissipated_J","side_outward_J"):
            assert abs(central[name]-shifted[name])<1e-29
        assert central["status"]==shifted["status"]=="balanced"
        print("Tilted beat aperture",pol,central["side_outward_J"],central["dissipated_J"])
    # Same complex susceptibility at both drive colors, different
    # friction during the shutter. Probe data do not enter the search.
    family = json.loads('{"task":"filmbeat","source":"synthetic","clock":"common","window_s":[0,3e-14],"substrate_n":1.52,"layers":[{"n":{"model":"lorentz","source":"synthetic","valid_nm":[500,700],"terms":[[0.0012,590,0.04],[0.00016,599,0.002],[0.00026,603,0.001],[0.00014,607,0.002],[0.001,620,0.04]]},"thickness_nm":120}],"lines":[{"wavelength_nm":600,"power_W":0.001,"phase_rad":0},{"wavelength_nm":606,"power_W":0.001,"phase_rad":0}],"strength_path":{"layer":0,"probe_nm":603}}')
    base,cycle = [r["result"]["strength_path"] for r in run_case(
        [family,dict(family,window_s=[0,period])])]
    low,high = base["dissipated_J"]
    assert 3.73e-18<low<3.75e-18 and 5.95e-18<high<5.97e-18
    a,b = base["ends"]
    assert abs(a["deficit_J"]-b["deficit_J"])<1e-29
    assert abs(a["probe_index"][1]-b["probe_index"][1])>.23
    assert abs(cycle["dissipated_J"][0]-cycle["dissipated_J"][1])<1e-29
    terms = family["layers"][0]["n"]["terms"]
    def eps(s,w):
        return 1+sum(f/(1-(l/w)**2-1j*g*l/w) for f,(_,l,g) in zip(s,terms))
    for w in (600,606):
        assert abs(eps(a["strengths"],w)-eps(b["strengths"],w))<1e-12
    def probe(**box):
        reading = dict(source="synthetic hard intervals",kind="synthetic",**box)
        return dict(family,strength_path=dict(layer=0,probe_nm=602.95,reading=reading))
    double,one,none = [v["result"]["strength_path"]["conditioned"] for v in run_case(
        [probe(n=[.992,.994]),probe(n=[.992,.994],k=[.20,.27]),probe(n=[1.1,1.2])])]
    assert len(double["regions"])==2 and len(one["regions"])==1
    assert none["status"]=="excluded"
    for j in range(501):
        mix = j/500
        strengths = [(1-mix)*x+mix*y for x,y in zip(a["strengths"],b["strengths"])]
        nk = cmath.sqrt(eps(strengths,602.95))
        for test,condition in [(double,True),(one,.20<=nk.imag<=.27)]:
            accepted = any(r["mix"][0]<=mix<=r["mix"][1] for r in test["regions"])
            assert accepted==(.992<=nk.real<=.994 and condition)
    print("Conditional heat",double,one)
    from os_photonics.oscillator_hull import infer
    hull = json.loads('{"case":{"task":"filmbeat","source":"synthetic","clock":"common","window_s":[0,3e-14],"substrate_n":1.52,"layers":[{"n":{"model":"lorentz","source":"synthetic","valid_nm":[500,700],"terms":[[0.0012,590,0.04],[0.00016,599,0.002],[0.00026,603,0.001],[0.00014,607,0.002],[0.001,620,0.04],[0.0003,605,0.006]]},"thickness_nm":120}],"lines":[{"wavelength_nm":600,"power_W":0.001,"phase_rad":0},{"wavelength_nm":606,"power_W":0.001,"phase_rad":0}]},"layer":0,"readings":[]}')
    free = infer(**hull,run=run_case)
    assert free["vertex_count"]==5 and free["dimension_before_readings"]==2
    assert max(abs(x*1e18-y) for x,y in zip(free["dissipated_J"],[5.407018,7.583245]))<1e-5
    row = dict(kind="synthetic",source="follow-up",wavelength_nm=603,
               real=[.9795,.9815],imag=[.3071,.3091])
    hull["readings"] = [row]
    conditioned = json.loads(subprocess.check_output(
        [sys.executable,"-m","os_photonics.oscillator_hull"],input=json.dumps(hull),text=True))
    assert conditioned["vertex_count"]==4
    assert max(abs(x*1e18-y) for x,y in zip(conditioned["dissipated_J"],[6.464129,6.530984]))<1e-5
    terms6 = hull["case"]["layers"][0]["n"]["terms"]
    for vertex in conditioned["vertices"]:
        value = 1+sum(f/(1-(l/603)**2-1j*g*l/603) for f,(_,l,g)
                      in zip(vertex["strengths"],terms6))
        assert abs(abs(value.real-.9805)-.001)<1e-11
        assert abs(abs(value.imag-.3081)-.001)<1e-11
    bad = dict(hull,readings=[dict(row,imag=[-.1,-.01])])
    assert infer(**bad,run=run_case)["status"]=="excluded"
    print("Passive hull",free["dissipated_J"],conditioned["dissipated_J"])
    middle = [[(x+y)/2,l,g] for x,y,(_,l,g) in zip(a["strengths"],b["strengths"],terms)]
    family["layers"][0]["n"]["terms"] = middle
    del family["strength_path"]
    assert abs(run_case(family)["result"]["dissipated_J"]-(low+high)/2)<1e-29
    print("Passive family",base)
    print("Film gate",partial,energy)
    grating = examples["crossedbeat"]
    near = by_name["crossedbeat"]
    slab = dict(grating,device=dict(grating["device"],indices=[[1.5]]))
    del slab["rectangle_nm"]
    finer,far,flat,film = [r["result"] for r in run_case([
        dict(grating,device=dict(grating["device"],harmonics=2)),
        dict(grating,z_nm=1400),slab,
        dict(examples["filmbeat"],substrate_n=1,layers=[dict(n=1.5,thickness_nm=80)])])]
    for out in (near,finer,far,flat):
        assert abs(out["cell_incoherent_error_J"])<1e-28
        assert abs(out["full"]["closure_J"])<1e-28
    assert 8.32e-18<near["full"]["upper_forward_J"]<8.34e-18
    assert 8.39e-18<finer["full"]["upper_forward_J"]<8.42e-18
    assert finer["neglected_J"]>1.3e-18 and abs(far["neglected_J"])<2e-23
    assert abs(flat["full"]["lower_forward_J"]/film["transmitted_J"]-1)<1e-10
    phase = near["phase_error"]
    assert 1.39e-18<phase["worst_abs_J"]<1.40e-18
    assert near["full"]["phase_scan"]["high"]["energy_J"]-near["radiative"]["phase_scan"]["low"]["energy_J"]>8e-18
    def shifted(t):
        return dict(grating,lines=[dict(row,phase_rad=i*t) for i,row in enumerate(grating["lines"])])
    for w in [phase["low"],phase["high"]]:
        v = run_case(shifted(w["phase_rad"]))["result"]
        assert abs(v["neglected_J"]-w["energy_J"])<1e-29
    limited = run_case(dict(grating,phase_span_rad=[0,.2]))["result"]["phase_error"]
    assert limited["high"]["phase_rad"]==0 and limited["low"]["phase_rad"]==.2
    import runpy
    from os_photonics.beat_calibration import infer as calibrate
    example = Path(__file__).resolve().parents[1]/"examples"/"beat_readback.py"
    packets = runpy.run_path(str(example))["experiment"]()
    for i,pkt in enumerate(packets):
        result = json.loads(subprocess.check_output(
            [sys.executable,"-m","os_photonics.beat_calibration"],
            input=json.dumps(pkt),text=True))
        assert result["status"]=="fit_compatible"
        assert any(a<=.55<=b for a,b in result["phase_rad"])
        assert result["joint_compatible"]==(i==0)
        print("Beat readback",i,result)
    # A common offset fitted once cannot be changed between held gates.
    def datum(name,value):
        return dict(id=name,coefficients_J=[0,1,0],saturated=False,reading_J=value)
    twin = dict(source="synthetic",clock="same",gain=[1,1],offset_J=[-.1,.1],
                fit=[datum("fit",[-.2,.2])],holdout=[datum("a",[.05,.05]),datum("b",[-.05,-.05])])
    check = calibrate(**twin)
    assert len(check["phase_rad"])==2
    assert all(v["compatible"] for v in check["holdout"]) and not check["joint_compatible"]
    twin["fit"][0]["saturated"] = True
    assert calibrate(**twin)["status"]=="unresolved"
    from os_photonics.beat_timing import infer as timing_fit
    timing = runpy.run_path(str(example.with_name("beat_timing.py")))["experiment"]()
    joint = json.loads(subprocess.check_output(
        [sys.executable,"-m","os_photonics.beat_timing"],input=json.dumps(timing),text=True))
    regions = joint["regions"]
    print("Beat timing",regions,joint["holdout"])
    assert len(regions)==3 and joint["joint_compatible"]
    for v,t in zip(sorted(regions,key=lambda v:v["offset_s"]),(-167,33,233)):
        low,high = v["offset_s"]
        assert low<=t*1e-15<=high and high-low<1e-15
        assert v["phase_rad"][0]<=.4<=v["phase_rad"][1]
    survivor, = joint["holdout"][0]["compatible_regions"]
    lo,hi = regions[survivor]["offset_s"]
    assert lo<=33e-15<=hi
    assert timing_fit(**dict(timing,offset_s=[0,10e-15]))["status"]=="inconsistent"
    timing["holdout"][0]["gates"][1]["saturated"] = True
    assert timing_fit(**timing)["joint_compatible"] is None
    print("Crossed beat",near["neglected_J"],finer["neglected_J"],far["neglected_J"])
    print("Beat gate",r["lower_forward_J"],r["upper_forward_J"],r["closure_J"])
beat_controls()
from os_photonics.phase_moments import transmission as averaged_ports
def mirror(r):
    return dict(source="synthetic reciprocal",S=[[[r,0],[.6,0]],[[.6,0],[-r,0]]])

def phase_controls():
    config = dict(source="synthetic phase",wavelength_nm=532,basis="s",
                  sections=[mirror(-.8),mirror(.8)],run=run_case)
    def bounds(values):
        result = averaged_ports(**config,moments=[[v.real,v.imag] for v in values])
        assert result["status"]=="bounded"
        return result["transmission"]
    uniform_first = bounds([0j])
    for j,z in enumerate((1j,1+0j)):
        atom_mean = sum(abs(.36/(1-.64*sign*z))**2/2 for sign in (-1,1))
        assert abs(uniform_first[j]-atom_mean)<1e-12
        fixed = bounds([0j,z*z])
        assert max(abs(v-atom_mean) for v in fixed)<1e-12
    assert max(abs(v-1) for v in bounds([1+0j]))<1e-12
    # Nontrivial complex phase law held out from the support calculation.
    atoms = [(0.2,1+0j),(.3,1j),(.5,-.8-.6j)]
    actual = sum(p*abs(.36/(1-.64*z))**2 for p,z in atoms)
    data = [sum(p*z**j for p,z in atoms) for j in (1,2)]
    prior = bounds(data[:1])
    after = bounds(data)
    assert prior[0]<after[0]<actual<after[1]<prior[1]
    try:
        bounds([.9+0j,-.9+0j])
    except ValueError:
        pass
    else:
        raise AssertionError("incompatible moments")
    print("Phase moments",uniform_first,prior,after,actual)

phase_controls()

from os_photonics.phase_moments import shutter
def shutter_controls():
    q = run_case(dict(task="examples"))["piston"]
    opts = dict(sections=[mirror(-.8),mirror(.8)],basis="s",run=run_case)
    full = shutter(q,**opts)
    assert abs(full["transmitted_fraction"]-.36**2/(1-.64**2))<1e-12
    assert full["moment_bounds"]["status"]=="bounded"
    assert abs(full["reference"]["fractions"][0]-.5)<1e-12
    # Clip a longer ramp to 2.6 turns and a nonzero phase center.
    import cmath
    import math as m
    def z(t):
        return (.17+(t-.5)*10.4*m.pi)*633/(4*m.pi)
    ramp = dict(q,history_s_nm=[[0,z(0)],[1,z(1)]],window_s=[.25,.75])
    value = shutter(ramp,**opts)
    n = 8192
    independent = sum(abs(.36/(1-.64*cmath.exp(1j*(.17+5.2*m.pi*((j+.5)/n-.5)))))**2
                      for j in range(n))/n
    assert abs(independent-value["transmitted_fraction"])<2e-9
    hold = shutter(dict(ramp,history_s_nm=[[0,0],[1,0]]),**opts)
    assert abs(hold["transmitted_fraction"]-1)<1e-12
    assert shutter(dict(q,window_s=[-.1,.4]),**opts)["status"]=="unresolved"
    print("Shutter loop",full["transmitted_fraction"],value["transmitted_fraction"],independent)
shutter_controls()

from os_photonics.delayed_cavity import evolve
def delay_controls():
    import math
    dt = 1e-10
    args = dict(clock="synthetic slots",source="synthetic",sections=[mirror(-.8),mirror(.8)],
                basis="s",wavelength_nm=633,one_way_s=dt,run=run_case)
    pulse = evolve(**args,incident=[[1,0]]+[[0,0]]*79,phase_rad=[0.]*80,
                   window_s=[1.5*dt,3.25*dt])
    for i,row in enumerate(pulse["slots"]):
        expected = .36**2*.64**(i-1) if i%2 else 0.
        assert abs(row["transmitted_W_m"]-expected)<1e-14
    assert abs(pulse["window_transmitted_J_m"]/dt-.36**2*(.5+.25*.64**2))<1e-14
    assert abs(pulse["transmitted_J_m"]/dt-.36**2/(1-.64**2))<1e-14
    step = evolve(**args,incident=[[1,0]]*96,phase_rad=[0.]+[math.pi]*95,
                  window_s=[dt,3*dt],initial="equilibrium")
    static = (.36/1.64)**2
    assert abs(step["window_transmitted_J_m"]/(2*dt)-1)<1e-13
    assert abs(step["slots"][-1]["transmitted_W_m"]-static)<1e-8
    for r in (step,pulse):
        assert abs(r["balance_J_m"])/dt<1e-12
        assert abs(sum(r["deficit_J_m"]))/dt<1e-12
    print("Cavity delayed vs static",step["window_transmitted_J_m"]/(2*dt),static)
delay_controls()

from os_photonics.delayed_cavity import ramp
def continuous_controls():
    dt = 2.**-30
    q = dict(run_case(dict(task="examples"))["piston"],
             history_s_nm=[[0.,0.],[dt,158.25],[64*dt,158.25]],window_s=[dt,2*dt])
    opts = dict(sections=[mirror(-.8),mirror(.8)],basis="s",run=run_case,round_trip_s=dt)
    r = ramp(q,**opts)
    assert r["status"]=="integrated"
    assert abs(r["transmitted_fraction"]-(.36**2+.64**2))<1e-12
    assert abs(r["quasi_static"]["transmitted_fraction"]-(.36/1.64)**2)<1e-12
    # At each additional delay the old field is multiplied by -0.64.
    import math
    expected = []
    for j in range(8):
        center = .36/1.64+(-.64)**j*(.36-.36/1.64)
        amplitude = .64*(-.64)**j
        fraction = .5 if j in (0,7) else 1.
        # cos(pi*u) integrates to -1/pi on the second half and
        # +1/pi on the first. The geometric coefficients differ.
        cross = (-1 if j==0 else 1 if j==7 else 0)/math.pi
        expected.append(fraction*(center**2+amplitude**2)+2*center*amplitude*cross)
    window = dict(q,window_s=[1.5*dt,8.5*dt])
    expected = sum(expected)/7
    exact = ramp(window,**opts)
    short = ramp(window,paths=5,**opts)
    assert abs(exact["transmitted_fraction"]-expected)<1e-12
    assert short["status"]=="truncated" and short["interval"][0]<expected<short["interval"][1]
    print("Delayed phase ramp",r["transmitted_fraction"],expected,short["interval"])
continuous_controls()
def collection_controls():
    probe = original_examples["voxfocus"]
    for h in (30.,6.):
        a = run_case(dict(probe,basis="radial",radial=10,matched=True,
                          device=dict(probe["device"],pitch_nm=h)))["result"]
        b = run_case(dict(original_examples["miefocus"],n=[1.5,.02],matched=True,
                          radius_nm=h*(3/(4*math.pi))**(1/3)))["result"]
        x,y = [complex(*r["matched"]["reverse"]["amplitude"]) for r in (a,b)]
        gap = abs(x-y)/abs(y)
        assert gap<(.01 if h==30 else .0003)
        assert a["matched"]["reverse"]["power_W"]<.2*a["reflected_W"]
        assert abs(a["matched"]["extinction_error_W"])<1e-18
        print("Focused return",h,x,y,gap)
    vortex = run_case(dict(probe,basis="radial",charge=1,matched=True))["result"]
    assert vortex["reflected_W"]>8e-10 and vortex["matched"]["reverse"]["power_W"]<1e-32

collection_controls()

def reciprocity_controls():
    import math,cmath
    base,a,b = json.loads('[{"task":"voxfocus","device":{"wavelength_nm":532,"pitch_nm":30,"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[1,0,1],"n":[1.2,0.01]}]},"source":"synthetic","power_W":0.001,"na":0.8,"radial":10,"fields":true},{"source":"synthetic illumination","basis":"x","charge":1,"na":0.71,"focus_nm":[20,-30,70]},{"source":"synthetic receive","basis":"radial","charge":-1,"na":1,"focus_nm":[-11,50,-80]}]')
    ab,ba = [v["result"] for v in run_case([dict(base,**x,receiver=y) for x,y in ((a,b),(b,a))])]
    z = complex(*ab["receiver"]["amplitude"])
    assert abs(z-complex(*ba["receiver"]["amplitude"]))<1e-13
    assert 26e-12<ab["receiver"]["power_W"]<27e-12
    assert ba["reflected_W"]>7*ab["reflected_W"]
    # Independent field projection using the full backward hemisphere.
    direct = 0j
    for point in ab["angular"]:
        x,y,w = point["direction"]
        if w>=0:
            continue
        phi = math.atan2(-y,-x)
        phase = -phi+2*math.pi*(-11*x+50*y-80*w)/532
        p = [-w*math.cos(phi),-w*math.sin(phi),-math.hypot(x,y)]
        dot = sum(v*complex(*u) for v,u in zip(p,point["outgoing"]))
        direct += point["weight_sr"]*cmath.exp(1j*phase)*dot
    assert abs(direct/math.sqrt(2*math.pi)-z)<1e-13
    scan = dict(half_span_nm=[300,0,0],atol_W=1e-15)
    def request(n,**kwargs):
        return dict(base,**a,fields=False,radial=n,azimuth=2*n,
                    receiver=dict(b,scan=dict(scan,**kwargs)))
    coarse,fine,limited = [v["result"]["receiver"]["scan"] for v in run_case(
        [request(10),request(16),request(10,max_intervals=1)])]
    assert limited["status"]=="unresolved"
    for r in (coarse,fine):
        assert r["status"]=="bounded_grid"
        for key in ("minimum_W","maximum_W"):
            low,high = r[key]
            assert 0<=high-low<=1e-15
            assert abs(low-fine[key][0])<1e-17
    peak = fine["maximum"]
    assert .57<peak["t"]<.58 and 74e-12<peak["power_W"]<76e-12
    direct_peak = run_case([dict(base,**a,fields=False,radial=16,azimuth=32,
        receiver=dict(b,focus_nm=[-11+300*peak["t"],50,-80]))])[0]["result"]["receiver"]
    assert abs(complex(*direct_peak["amplitude"])-complex(*peak["amplitude"]))<1e-13
    assert fine["continuous_pupil"]["amplitude_error"]<1e-15
    assert coarse["continuous_pupil"]["amplitude_error"]<7e-10
    # Independent composite Simpson on the same fixed dipoles at the coarse peak.
    check = run_case(dict(request(10),fields=True))["result"]
    t = coarse["maximum"]["t"]
    def simpson(m):
        result = 0j
        k = 2*math.pi/532
        for i in range(m+1):
            theta = math.pi*i/(2*m)
            s,c = math.sin(theta),math.cos(theta)
            weight = 1 if i in (0,m) else (4 if i%2 else 2)
            for j in range(40):
                phi = (j+.5)*math.pi/20
                x,y = math.cos(phi),math.sin(phi)
                for cell in check["cells"]:
                    X,Y,Z = cell["center_nm"]
                    phase = k*(s*x*(X+11-300*t)+s*y*(Y-50)+c*(Z+80))-phi
                    projection = sum(p*complex(*z) for p,z in zip(
                        (c*x,c*y,-s),cell["moment_nm3"]))
                    result += weight*s*cmath.exp(1j*phase)*projection
        return result*1j*k*k/532*math.pi/(6*m)*math.sqrt(2*math.pi)/40
    ref = simpson(128)
    assert abs(ref-simpson(64))<1e-10
    assert abs(ref-complex(*coarse["maximum"]["amplitude"]))<coarse["continuous_pupil"]["amplitude_error"]
    loose = dict(base["device"],rtol=.02)
    strong = dict(base["device"],cells=[base["device"]["cells"][0],
                                        dict(ijk=[1,0,0],n=[.05,1.4])])
    approx,resonant = [v["result"] for v in run_case(
        [dict(request(10),device=d) for d in (loose,strong)])]
    assert resonant["receiver"]["scan"]["coupled"]=={"status":"no_contraction"}
    assert approx["status"]=="power_unresolved"
    s = approx["receiver"]["scan"]
    assert s["continuous_pupil"]["maximum_W"][1]<peak["power_W"]
    c = s["coupled"]
    assert c["status"]=="bounded_dipoles" and .055<c["contraction"]<.056
    assert c["maximum_W"][0]<peak["power_W"]<c["maximum_W"][1]
    def exposure(window,law="linear"):
        return request(10,exposure=dict(times_s=[0,1],window_s=window,
            clock="common",source="synthetic stage",interpolation=law))
    cases = [exposure(w) for w in ([0,1],[.25,.625],[-.1,.5])]+[exposure([0,1],"unknown")]
    cli = subprocess.check_output([sys.executable,"-m","os_photonics"],
                                  input=json.dumps(cases),text=True)
    full,part,outside,unknown = [v["result"]["receiver"]["scan"]["exposure"] for v in json.loads(cli)]
    assert outside["status"]=="incomplete_coverage" and unknown["status"]=="unknown_motion"
    assert 46e-12<full["mean_W"]<47e-12 and full["coherent_W"]<10e-12
    # Project the full backward field at each time, then integrate power.
    rays = []
    for point in check["angular"]:
        x,y,w = point["direction"]
        if w>=0:
            continue
        phi = math.atan2(-y,-x)
        phase = -phi+2*math.pi*(-11*x+50*y-80*w)/532
        p = [-w*math.cos(phi),-w*math.sin(phi),-math.hypot(x,y)]
        dot = sum(v*complex(*u) for v,u in zip(p,point["outgoing"]))
        rays.append((point["weight_sr"]*cmath.exp(1j*phase)*dot/math.sqrt(2*math.pi),
                     2*math.pi*300*x/532))
    for gate in (full,part):
        start,end = gate["window_s"]
        energy = 0
        for i in range(129):
            t = 2*(start+(end-start)*i/128)-1
            amp = sum(v*cmath.exp(1j*t*f) for v,f in rays)
            energy += (1 if i in (0,128) else (4 if i%2 else 2))*abs(amp)**2
        assert abs(energy*(end-start)*.001/384-gate["energy_J"])<1e-18
    print("Moving receiver exposure",full,part)
    print("Receive scan",fine)
    print("Reciprocal focused modes",z,ab["receiver"]["power_W"])

reciprocity_controls()
_worker_scope.close()

from os_photonics.cubepolar import build, replay

aperture = {"task":"cubereceiver","mode_goal":False,"device":{"task":"cubewave","cells":[{"ijk":[0,0,0],"n":[1.7,0.03]}],"pitch_nm":40,"wavelength_nm":532,"nodes":4},"axis":[0,0.6,0.8],"x_axis":[1,0,0],"distance_m":0.001,"size_m":[0.0006,0.0004],"irradiance_W_m2":1000,"reference_W":1e-12,"analyzer":[[0.6,0],[0,0.8]],"nodes":6,"reference_phase_rad":0.7}
packet = json.loads(json.dumps(build(aperture, [1,0,0], "synthetic 40 nm cube")))
pure = replay(packet, [(1,.8,.36-.48j)])
scrambled = replay(packet, [(.5,.8,.36-.48j),(.5,-.8,-.36+.48j)])
direct = solve(dict(aperture,device=dict(aperture["device"],polarization=[.8,[.36,-.48],0])))["result"]
for key in ("collected_W","selected_W","mode_W","beat_W","plus_W","minus_W"):
    assert abs(pure[key]-direct[key]) < 1e-26
assert scrambled["mode_W"] == pure["mode_W"] and scrambled["beat_W"] == 0
assert abs(pure["beat_W"]*1e15+6.65751)<.001
assert pure["mode_W"] < pure["selected_W"] < pure["collected_W"]
for invalid_packet, states in ((packet,[(1,1,1)]),(dict(packet,selected_W=[0,0,[0,0]]),[(1,1,0)])):
    try:
        replay(invalid_packet,states)
    except ValueError:
        pass
    else:
        raise AssertionError("invalid polarization packet or state")
print("Polarized receiver packet", packet["holdout"],pure,scrambled)

from os_photonics.cubepolar import coherency_bounds

for xx, xy in ((.5,0.), (.4,.2+.3j), (.64,.8*(.36+.48j)), (0.,0.)):
    bounds = coherency_bounds(packet,xx,xy)
    assert bounds["status"]=="computed"
    for sign, endpoint in zip((-1,1),bounds["beat_W"]):
        states = [(p,sign*complex(*x),sign*complex(*y)) for p,x,y in bounds["upper_states"]]
        assert abs(sum(p*x*y.conjugate() for p,x,y in states)-xy)<1e-12
        assert abs(sum(p*abs(x)**2 for p,x,y in states)-xx)<1e-12
        actual = replay(packet, states)
        assert abs(actual["beat_W"]-endpoint)<1e-26
    if xx==.5:
        diagonal = replay(packet,[(.5,1,0),(.5,0,1)])
        assert abs(diagonal["mode_W"]-bounds["mode_W"])<1e-27
        assert abs(diagonal["beat_W"])<bounds["beat_W"][1]
        print("Coherency-only beat W",bounds["beat_W"])
try:
    coherency_bounds(packet,.5,.51j)
except ValueError:
    pass
else:
    raise AssertionError("indefinite coherency")

from os_photonics.cubepolar import aperture_bounds

# Synthetic normalized response. C = 2 + Q, S = (1 + V)/2.
control = dict(packet, collected_W=[3,1,[0,0]], selected_W=[.5,.5,[0,.5]],
               mode_row_sqrt_W=[[.5,0],[0,.5]])
cap = aperture_bounds(control,[2.6,2.8],"synthetic polarimeter")
for got, expected in zip(cap["selected"]["range_W"],(.1,.9)):
    assert abs(got-expected)<1e-13
for got, expected in zip(cap["mode"]["range_W"],(.05,.45)):
    assert abs(got-expected)<1e-13
assert aperture_bounds(control,[3.1,4],"synthetic")["status"]=="inconsistent"
flat = aperture_bounds(dict(control,collected_W=[1,1,[0,0]]),[1,1],"synthetic")
assert flat["selected"]["range_W"] == [0.,1.]
limit = aperture_bounds(packet,[1.45e-16,1.46e-16],"synthetic 40 nm cube")
assert limit["status"]=="computed"
for key in ("selected","mode"):
    for value,witness in zip(limit[key]["range_W"],limit[key]["witnesses"]):
        q,u,v = witness["quv"]
        assert q*q+u*u+v*v<=1+1e-12
        observed = coherency_bounds(packet,(1+q)/2,complex(u,v)/2)
        assert abs(observed[key+"_W"]-value)<1e-27
        assert 1.449999e-16<observed["collected_W"]<1.460001e-16
print("Aperture strip",limit)

from tempfile import TemporaryDirectory
from os_photonics import cubepolar

with TemporaryDirectory() as root:
    saved = Path(root)/"response.json"
    command = [sys.executable,"-I","-m","os_photonics.cubepolar"]
    seed = dict(request=aperture,input_x=[1,0,0],source="synthetic 40 nm cube")
    saved.write_text(subprocess.check_output(command,input=json.dumps(seed),text=True),encoding="utf-8")
    queries = [{"ensemble":[[1,[.8,0],[.36,-.48]]]},{"xx":.5,"xy":[0,0]},
               {"collected_range_W":[1.45e-16,1.46e-16],"source":"synthetic 40 nm cube"}]
    # -I -S excludes the caller directory and installed site packages.
    reader = [sys.executable,"-I","-S",cubepolar.__file__,str(saved)]
    responses = json.loads(subprocess.check_output(reader,input=json.dumps(queries),text=True))
    assert responses == [pure, coherency_bounds(packet,.5,0), limit]
    bad = subprocess.run(reader,input='{"wavelength_nm":633}',text=True,capture_output=True)
    assert bad.returncode and not bad.stdout and "expected ensemble" in bad.stderr

finite_steps = {"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64,"slit_layer_steps":[{"layer":0,"delta_nm":-80},{"layer":0,"delta_nm":30},{"layer":1,"delta_nm":12}]}
changed = solve(finite_steps)["result"]["angular"]
assert changed["slit_T_per_nm"][1] < 0 and changed["slit_step_T"][2] > changed["slit_T"]
print("Finite layer slit",changed["slit_T"],changed["slit_step_T"])

refined_request = dict(request, select=dict(request["select"],compare_harmonics=2,tolerance=.004))
noisy_strip = dict(strip,coverage=dict(strip["coverage"],
    measurement_error=dict(norm_limit_W=.001,source="synthetic sample error")))
refined_case, noisy_case = solve([refined_request,noisy_strip])
higher = refined_case["result"]["selection"]["refinement"]
assert .9e-6 < higher["harmonic"]["worst_W"] < 1e-6
assert 4.4e-6 < higher["combined"]["worst_W"] < 4.5e-6
noisy = noisy_case["result"]["coverage"]
assert .01891 < noisy["measurement_error"]["per_mode_radius_sqrt_W"][0] < .01892
assert .00020 < noisy["forward_W"][0] < .00021 and .0321 < noisy["forward_W"][1] < .0322
print("Grid and port diagnostics",higher["combined"]["worst_W"],noisy["forward_W"])

from os_photonics.redistribute import rank_segments

# -4u²+6u has its maximum 2.25 at 3/4, above both endpoints.
ranked = rank_segments(0,[2,1,2],[1,.125,0])
assert ranked["upper"]==2.25 and ranked["possible"]==[0,2]
assert rank_segments(0,[2,1],[.25,None])["upper"] is None
assert rank_segments(1,[0,.5],[0,.125])["possible"]==[0,1]
carrier_check = {"task":"cubewave","wavelength_nm":532,"pitch_nm":80,"cells":[{"ijk":[0,0,0],"n":[3,0.1]},{"ijk":[1,0,0],"n":[1.3,0.02]}],"refine_ijk":[[0,0,0]],"basis":"incident","direction":[0.6,0,0.8],"polarization":[0.8,0,-0.6],"background_n":1.2,"nodes":4}
carrier_result = solve(carrier_check)["result"]
assert abs(carrier_result["absorption_nm2"]-1155.055855)<1e-5
print("Oblique mixed cube absorption nm2",carrier_result["absorption_nm2"])

common_plate = {"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":2.2,"substrate_thickness_nm":1000000,"coherence":0.4,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64}
mixed = solve(common_plate)["result"]["angular"]
assert mixed["status"]=="sampled" and abs(mixed["slit_T"]-.20799273345)<1e-9
assert abs(mixed["R"]+mixed["T"]+mixed["A"]-1)<1e-10
print("Common plate phase", mixed["T"],mixed["slit_T"],mixed["A"])

two_intervals = {"task":"walkoff","waist_nm":100000,"source":"synthetic","stack":{"substrate_n":3,"wavelength_nm":532,"substrate_thickness_nm":107.32360305776318,"coherence":0.5,"polarization":"s"},"angular_samples":64,"slit_nm":[-400000,400000],"slit_coherence":{"source":"synthetic","range":[0,1],"observed_T":[0.61,0.611]}}
coherence_fit = solve(two_intervals)["result"]["angular"]["slit_coherence"]
a, b = coherence_fit["possible"]
assert .15<a[0]<a[1]<.18 and .81<b[0]<b[1]<.84
print("Coherence intervals",a,b)

from os_photonics.coherence import angle_intervals

scan = {"task":"walkoff","waist_nm":100000,"source":"synthetic","stack":{"substrate_n":3,"wavelength_nm":532,"substrate_thickness_nm":107.32360305776318,"coherence":0.5,"polarization":"s"},"angular_samples":64,"slit_nm":[-400000,400000],"slit_coherence":{"source":"synthetic","range":[0,1]}}
observations = [dict(angle_deg=0,reading=[.610,.611],source="synthetic zero"),
                dict(angle_deg=50,reading=[.447,.448],source="synthetic tilt")]
calibration = dict(gain=[.99,1.01],background=[-.03,.03],source="synthetic common")
shared = angle_intervals(scan, observations, predict_angle_deg=30, **calibration)
assert shared["status"]=="sampled"
def contains(intervals, value):
    return any(lo<=value<=hi for lo,hi in intervals)
assert contains(shared["sufficient"],21/128)
assert not contains(shared["possible"],106/128)
# At unit gain independent offsets can explain the high branch in each row.
for curve, row in zip(shared["curves"], observations):
    assert abs(sum(row["reading"])/2-curve["samples"][106])<.03
conflict = [observations[0],dict(observations[0],reading=[.59,.60])]
assert angle_intervals(scan,conflict,**calibration)["status"]=="inconsistent"
print("Shared calibration", shared["possible"], shared["sufficient"])
 
predicted = shared["reading_ranges"]
probe = .5556436117166782
assert contains(predicted,probe)
assert not contains(predicted,.569)
print("Predicted 30 degree reading", predicted)

# Upper offset is min(u,1-u). Its maximum is at a crossing
# inside the projected domain, not at the domain endpoints.
from os_photonics.coherence import _project
def chord(a,b):
    return dict(range=[0,1],samples=[a,b],interpolation_error=0)
_, bounds = _project([chord(1,0),chord(0,1)],[(0,1),(0,1)],(1,1),(-1,1),1,chord(0,0))
assert bounds == [[-.5,.5]]

faces = solve({"task":"backside","wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":2.2,"substrate_thickness_nm":1000000,"coherence":0.4,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93}],"layer_absorption":True,"back_layers":[{"n":[1.8,0.03],"thickness_nm":81},{"n":[2.3,0.1],"thickness_nm":49}],"alpha_power_m_inv":200})["result"]
assert max(map(abs, faces["layer_closure"])) < 1e-12
assert abs(faces["back_layers_A"][1]-.068449252865)<1e-10
print("Mixed plate layers",faces["front_layers_A"],faces["substrate_A"],faces["back_layers_A"])

from os_photonics.phaseclock import balanced_shift

clock_case = dict(task="phaseface",source="synthetic constant phase rate",wavelength_nm=633,
    orders=[[0,0]],receiver_uv=dict(vertices=[[0,0],[1,0],[1,1],[0,1]],
                                  triangles=[[0,1,2],[0,2,3]]),
    opd_nm=[[0]*4,[633]*4],exposure=dict(times_s=[0,1],interpolation="linear",
                 rate_e_s=1000,theta_rad=0.,clock="synthetic exposure"))
params = dict(source="synthetic common shutter",offset_s=[0,.125],pieces=8)
first = balanced_shift(clock_case,[[0,.25,1]],**params)
coupled = balanced_shift(clock_case,[[0,.25,1],[.5,.75,1]],**params)
for row in first["samples"]:
    a = math.tau*row["shift_s"]
    assert abs(row["balanced_e"]-1000*(math.cos(a)-math.sin(a))/math.tau)<1e-9
assert first["balanced_e"][1]>159
assert max(abs(v) for v in coupled["balanced_e"])<.77
assert all(abs(row["balanced_e"])<1e-9 for row in coupled["samples"])
assert balanced_shift(clock_case,[[.9,1.,1]],**params)["reason"]=="time_coverage"
print("Shared shutter e",first["balanced_e"],coupled["balanced_e"])

from os_photonics.phaseclock import clock_candidates

# A single rectangular window cannot distinguish shifts symmetric
# around a fringe maximum. The second phase quadrature resolves them.
timed = dict(clock_case,opd_nm=[[0]*4,[1266]*4],
             exposure=dict(clock_case["exposure"],times_s=[0,2]))
truth = .083
def fringe(t):
    return 1000*(math.sin(math.tau*(t+.125+truth))-math.sin(math.tau*(t+truth)))/math.tau
frames = [dict(window_s=[t,t+.125],balanced_e=1.17*fringe(t)-23.,
               error_e=.05,saturated=False) for t in [0,.25,.5,.75]]
cal = dict(source="synthetic gain and read bias",offset_s=[0,1],
           pieces=32,gain=[.5,2],bias_e=[-200,200])
joint = clock_candidates(timed,frames,**cal)
assert joint["status"]=="possible" and len(joint["candidates"])<=4
assert any(a["offset_s"][0]<=truth<=a["offset_s"][1] and
           a["gain"][0]<=1.17<=a["gain"][1] for a in joint["candidates"])
bad = [frames[0],dict(frames[0],balanced_e=frames[0]["balanced_e"]+100.)]
assert clock_candidates(timed,bad,**cal)["status"]=="inconsistent"
assert clock_candidates(timed,[frames[0],dict(frames[1],saturated=True)],**cal)["status"]=="unresolved"
print("Clock and gain",joint["candidates"])

# Opposite shutters must cancel. Give them different within-bin
# offsets. Each observation separately lies in its full bin range.
mismatch = []
for t,s in [(0,.062),(.5,.088)]:
    y = 1000*(math.sin(math.tau*(t+.125+s))-math.sin(math.tau*(t+s)))/math.tau
    mismatch.append(dict(window_s=[t,t+.125],balanced_e=y,error_e=.01,saturated=False))
cross = clock_candidates(timed,mismatch,[.06,.09],source="synthetic independent clocks",
                         gain=[1,1],bias_e=[0,0],pieces=1)
for record,intervals in zip(mismatch,cross["predicted_e"]):
    assert intervals[0][0]<record["balanced_e"]<intervals[0][1]
assert cross["status"]=="inconsistent"
assert max(a["offset_s"][1]-a["offset_s"][0] for a in joint["candidates"])<.01

future = clock_candidates(timed,frames,predict_window_s=[.125,.25],**cal)
assert any(c["prediction_e"][0]<=1.17*fringe(.125)-23<=c["prediction_e"][1]
           for c in future["candidates"])
# Four-frame mean (bias) plus (y0-y2+y1-y3)/(2 sqrt(2)).
# This identity holds both for true sines and for their chords.
target = sum(r["balanced_e"]*(.25+s/math.sqrt(8)) for r,s in zip(frames,[1,1,-1,-1]))
assert abs(target-(1.17*fringe(.125)-23))<1e-10
widths = []
for parts in (32,64):
    refined = future if parts==32 else clock_candidates(
        timed,frames,predict_window_s=[.125,.25],**dict(cal,pieces=parts))
    d = 2*math.tau*1000/(8*parts**2)
    ranges = []
    for c in refined["candidates"]:
        gap = d*c["gain"][1]
        # Absolute coefficients in the identity sum to sqrt(2).
        radius = math.sqrt(2)*(.05+gap)+gap
        lo,hi = c["prediction_e"]
        assert max(abs(lo-target),abs(hi-target))<=radius+1e-7
        ranges.append((lo,hi))
    assert any(lo<=target<=hi for lo,hi in ranges)
    widths.append(max(b for a,b in ranges)-min(a for a,b in ranges))
print("Shutter prediction widths",widths)
assert widths[1]<6 and widths[1]<widths[0]
assert clock_candidates(timed,frames,predict_window_s=[1,1.25],**cal)["reason"]=="time_coverage"
print("Withheld quadrature",future["candidates"])

paired_step = {"task":"walkoff","source":"synthetic","stack":{"wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":1.5,"substrate_thickness_nm":1000000,"coherence":1,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93},{"n":[2,0.03],"thickness_nm":50}]},"waist_nm":300000,"slit_nm":[420000,750000],"angular_samples":64,"slit_layer_steps":[{"layer":0,"delta_nm":2,"partner":{"layer":2,"delta_nm":-2}},{"layer":0,"delta_nm":2},{"layer":2,"delta_nm":-2}]}
paired = solve(paired_step)["result"]["angular"]
assert paired["status"]=="sampled"
assert abs(paired["slit_step_T"][0]-.489432840367)<1e-10
print("Paired deposition",paired["slit_step_T"],paired["step_error"])

from os_photonics.redistribute import slit_floor

transfer = dict(paired_step)
del transfer["slit_layer_steps"]
coarse = slit_floor(transfer,0,2,60,max_segments=1)
assert coarse["status"]=="unresolved" and coarse["minimum_T"][0] is None
sweep = slit_floor(transfer,0,2,30,tolerance=.0001)
assert len(sweep['segments'])<=10
lo,hi = sweep["minimum_T"]
assert sweep["status"]=="bounded_grid" and .475<lo<=hi<.477
segments = sweep["segments"]
assert min(segments[0]["endpoint_T"][0],segments[-1]["endpoint_T"][1])>.48
trial = [dict(l,thickness_nm=l["thickness_nm"]+sweep["witness_nm"]*(i-1))
         for i,l in enumerate(transfer["stack"]["layers"])]
direct = solve(dict(transfer,stack=dict(transfer["stack"],layers=trial)))["result"]
assert abs(direct["angular"]["slit_T"]-hi)<1e-12
grid_sweep = slit_floor(transfer,0,2,30,tolerance=.0001,grid_tolerance=.001)
assert sweep["grid_gap"]>.001>=grid_sweep["grid_gap"]
assert grid_sweep["status"]=="bounded_grid"
assert len(grid_sweep["segments"])>len(segments)
print("Slit gap on transfer",sweep["grid_gap"],grid_sweep["grid_gap"])
print("Slit floor",len(segments),sweep["witness_nm"],sweep["minimum_T"])

source_lines = [dict(source="synthetic equal power",wavelength_nm=w,polarization="p",power_W=1e-6)
                for w in (450,800)]
mixed_plate = dict(transfer,angular_samples=32,waist_nm=450000,atol=1e-6)
combined = slit_floor(mixed_plate,0,2,30,lines=source_lines,tolerance=.00015)
assert combined["status"]=="bounded_grid"
def line_T(wavelength,move):
    layers = [dict(l,thickness_nm=l["thickness_nm"]+move*(i-1))
              for i,l in enumerate(transfer["stack"]["layers"])]
    plate = dict(transfer["stack"],layers=layers,wavelength_nm=wavelength)
    return solve(dict(mixed_plate,stack=plate,angular_samples=64))["result"]["angular"]["slit_T"]
separate = (line_T(450,20)+line_T(800,0))/2
shared = sum(line_T(w,combined["witness_nm"]) for w in (450,800))/2
lo,hi = combined["minimum_T"]
assert separate<.408<lo<=hi and abs(shared-hi)<1e-6
print("Shared slit transfer",combined["witness_nm"],[lo,hi],separate,shared)

from os_photonics.redistribute import crossing_interval

# -1 + 2x ± x(1-x) include the extremal members of the family.
x0,x1 = crossing_interval(-1.,1.,.25)
assert abs(x0-(3-math.sqrt(5))/2)<1e-13 and abs(x1-(math.sqrt(5)-1)/2)<1e-13
assert crossing_interval(-1.,1.,None)==[0.,1.]

from os_photonics.redistribute import minimax

# Two materials, each donor/recipient pair can transfer one tick.
tiny = [dict(material_id=m,thickness_nm=1.,bounds_nm=[.9,1.1]) for m in "HHLL"]
targets = [dict(baseline=0.,slopes=a) for a in ([1,0,-2,0],[-.5,0,-1,0])]
mixtures = [[1,0],[0,1],[1,2],[1,1]]
costs = {(x,-x,y,-y):max(x-2*y,-.5*x-y)/10 for x in (-1,0,1) for y in (-1,0,1)}
for order in (mixtures,mixtures[::-1],mixtures*2):
    plan = minimax(tiny,targets,.1,1,1,order)
    assert abs(plan["lower"]+2/15)<1e-13
    assert abs(plan["upper"]-min(costs.values()))<1e-13
    assert costs[tuple(plan["delta_ticks"])]==min(costs.values())
    assert [v["thickness_nm"] for v in plan["layers"]]==[1+.1*t for t in plan["delta_ticks"]]
assert all(v["thickness_nm"]==1. for v in tiny)

from os_photonics.transfer_readout import read_transfer
response = dict(source="synthetic interpolation",restart=dict(
    device=dict(layers=[dict(n=1.5,material_id="same")]*3),
    challenge=dict(original=dict(angle_deg=45,signal_nm=600,baseline=-1e-9)),
    redistribution=dict(status="sampled",donor=0,amount_nm=.25,nominal_W=-1e-9,
        steps=[dict(layer=0,delta_nm=-.25,partner=dict(layer=i,delta_nm=.25)) for i in [1,2]],
        cost_W=[1e-9,-1e-9],error_W=[0.,2e-9])))
assert read_transfer(response,[.25,.25],1)["status"]=="exceeds"
assert read_transfer(response,[.25,.25],1,1e-9)["status"]=="unresolved"
assert read_transfer(response,[.25,.25],2)["status"]=="within"
assert read_transfer(response,[.25,.25])["status"]=="unresolved"
assert read_transfer(response,[.25,.26])["reason"]=="outside_transfer"
extremes = read_transfer(response,[0,.25],2)["ranges"][0]["cost_W"]
assert abs(extremes[0]+3e-9)<1e-20 and abs(extremes[1]-1e-9)<1e-20

illumination = solve({"task":"examples"})["linefocus"]
odd_heat = []
for pol in ("TE","TM"):
    device = dict(illumination["device"],polarization=pol,indices=[[[1.25,.05]]])
    reverse = [dict(range_deg=[-45,45],amplitude=[-1,0])]
    response = solve(dict(illumination,device=device,opposed_pupil=reverse))["result"]
    assert abs(response["backward_in_W"]-.0005)<1e-16
    odd_heat.append(response["absorbed_W"])
assert odd_heat[0]<1e-25 and 4.47e-6<odd_heat[1]<4.49e-6
print("Odd pupil absorption W",odd_heat)

from os_photonics.opposed import sample as sample_opposed, average as average_opposed
from os_photonics.subcell import quarter_grid

fixed = {"task":"linefocus","source":"synthetic","power_W":0.001,"length_y_m":0.000001,"center_m":[0,0,0],"device":{"wavelength_nm":532,"pitch_nm":30,"indices":[[[1.3,0.04]],[[1.2,0.01]]],"polarization":"TM","padding_cells":2,"pml_cells":5},"pupil":[{"range_deg":[-45,45],"amplitude":[1,0]}],"collection_deg":[-20,20],"opposed_pupil":[{"range_deg":[-45,45],"amplitude":[1,0]}]}
packet = json.loads(json.dumps(sample_opposed(fixed),allow_nan=False))
mean = average_opposed(packet,[.6,.4],source="synthetic 3:1 dwell")
held = [r["result"] for r in solve([dict(fixed,opposed_pupil=[
    dict(range_deg=[-45,45],amplitude=[.6,b])]) for b in (.8,-.8)])]
for key in ("absorbed_W","collected_W","forward_out_W","backward_out_W"):
    assert abs(mean[key]-(3*held[0][key]+held[1][key])/4)<1e-12
densities = [quarter_grid(r["heat"])["grid"]["generation_W_m3"] for r in held]
assert max(abs(v-(3*a+b)/4) for v,a,b in zip(
    mean["grid"]["generation_W_m3"],*densities))*math.prod(mean["grid"]["spacing_m"])<1e-13
assert mean["quadrature_mismatch_W"]<1e-12
try:
    average_opposed(packet,[1.,.01],source="invalid coherence")
except ValueError:
    pass
else:
    raise AssertionError("nonphysical phase moment")
print("Opposed dwell W",mean["absorbed_W"],mean["collected_W"],mean["balance_error_W"])

from os_photonics.opposed import shutter
triangle = dict(solve({"task":"examples"})["piston"],wavelength_nm=532,
                history_s_nm=[[0,-133],[.5,133],[1,-133]])
uniform = shutter(packet,triangle)
assert abs(uniform["nominal"]["absorbed_W"]-sum(r[0] for r in packet["cells_W"]))<1e-16
assert shutter(packet,dict(triangle,interpolation="unknown"))["status"]=="unresolved"
# An affine ramp with bounded sample errors. Uniform shift is admissible.
ramp = dict(triangle,history_s_nm=[[0,-35],[1,50]],theta_rad=.3,window_s=[.1,.9])
uncertain = shutter(packet,dict(ramp,interpolation="bounded_acceleration",
    motion_bound=dict(source="synthetic translation",sample_error_nm=1.,acceleration_nm_s2=0)))
assert uncertain["status"]=="outer_only"
for sign in (-1,1):
    translated = shutter(packet,dict(ramp,history_s_nm=[[0,-35+sign],[1,50+sign]]))
    for key in ("absorbed_W","collected_W"):
        lo,hi = uncertain["ranges_W"][key]
        assert lo<=translated["nominal"][key]<=hi
print("Opposed ramp W",uncertain["ranges_W"]["absorbed_W"])

clocked = shutter(packet,dict(ramp,clock_offset=dict(source="synthetic clock",range_s=[-.05,.05])))
for shift in (-.05,.012,.05):
    held = shutter(packet,dict(ramp,window_s=[.1+shift,.9+shift]))
    lo,hi = clocked["ranges_W"]["absorbed_W"]
    assert lo<=held["nominal"]["absorbed_W"]<=hi

from os_photonics.opposed import linear_readout

# A constant-speed phase, clock interval centered on the maximum.
# Mean phasor amplitude is sinc(pi/4). Shift by ±1/8 turn from peak.
f = packet["forward_W"]
b = packet["backward_W"]
u,v,w = [x-y for x,y in zip(f,b)]
clock = dict(triangle,history_s_nm=[[0,0],[1,266]],window_s=[.375,.625],
             theta_rad=math.atan2(w,v)-math.pi,
             clock_offset=dict(source="synthetic shift",range_s=[-.125,.125]))
def meter(x,y):
    return linear_readout(packet,clock,source="synthetic output difference",
                          forward=x,backward=y)["range_W"]
low,high = meter(1.,-1.)
amp = math.hypot(v,w)*math.sin(math.pi/4)/(math.pi/4)
assert abs(high-u-amp)<1e-15 and abs(low-u-amp/math.sqrt(2))<1e-15
p,q = meter(1.,0.),meter(0.,1.)
assert high-low < p[1]-p[0]+q[1]-q[0]
print("Opposed shared timing W",[low,high],[p[0]-q[1],p[1]-q[0]])

from os_photonics.opposed import heat_history
timestamps = [0.,.23,.74,1.]
nodes = [[0,0,-15e-9],[0,0,15e-9]]
mapping = [0]*4+[1]*4
mapped = heat_history(packet,triangle,timestamps,nodes,mapping,source="two depth bins")
assert abs(mapped["energy_J"]-uniform["nominal"]["absorbed_W"])<1e-15
assert max(map(abs,mapped["power_error_W"]))<1e-18
for i,(l,r) in enumerate(zip(timestamps,timestamps[1:])):
    direct = shutter(packet,dict(triangle,window_s=[l,r]))["nominal"]["grid"]
    powers = [v*math.prod(direct["spacing_m"]) for v in direct["generation_W_m3"]]
    optical = sum(p*(j//2-1.5)*15e-9 for j,p in enumerate(powers))
    nodal = sum(p*x[2] for p,x in zip(mapped["extra_power_W"][i],nodes))
    assert abs(nodal-optical-mapped["moment_change_W_m"][i][2])<1e-24
assert heat_history(packet,dict(triangle,interpolation="unknown"),timestamps,
                    nodes,mapping,source="incomplete")["status"]=="unresolved"
print("Heat map J",mapped["energy_J"],mapped["moment_change_W_m"])

corners = [[x,0,z] for z in (-30e-9,30e-9) for x in (-15e-9,15e-9)]
shares = []
for i in range(8):
    u,v = (i%2+.5)/2,(i//2+.5)/4
    shares.append([[0,(1-u)*(1-v)],[1,u*(1-v)],[2,(1-u)*v],[3,u*v]])
spread = heat_history(packet,triangle,timestamps,corners,shares,source="bilinear corner weights")
assert max(abs(row[2]) for row in mapped["moment_change_W_m"])>1e-17
assert max(abs(v) for row in spread["moment_change_W_m"] for v in row)<1e-26
assert abs(mapped["energy_J"]-spread["energy_J"])<1e-18
for invalid in ([[0,.25],[1,.5]],[[0,.5],[0,.5]],[[0,1.1],[1,-.1]]):
    try:
        heat_history(packet,triangle,timestamps,corners,[invalid]*8,source="bad map")
    except ValueError:
        pass
    else:
        raise AssertionError("accepted invalid weights")
print("Corner mapping W m",spread["moment_change_W_m"])

from os_photonics.opposed import predict

observed = [dict(source="synthetic held dwell",channel=key,value_W=mean[k],
                 error_W=1e-9,saturated=False)
            for key,k in [("forward_W","forward_out_W"),("backward_W","backward_out_W")]]
lo1,hi1 = predict(packet,observed[:1],"absorbed_W")["range_W"]
answer = predict(packet,observed,"absorbed_W")
lo,hi = answer["range_W"]
assert lo1<6e-7 and hi1>3.5e-6
assert lo<=mean["absorbed_W"]<=hi and hi-lo<4e-9
# The two-strip parallelogram is inside the disk. Invert its normals
# independently to obtain the half-width for equal observation errors.
_,bx,by = packet["forward_W"]
_,cx,cy = packet["backward_W"]
_,hx,hy = [math.fsum(t) for t in zip(*packet["cells_W"])]
factor = (abs(hx*cy-hy*cx)+abs(hy*bx-hx*by))/abs(bx*cy-by*cx)
assert abs((hi-lo)/2-1e-9*factor)<1e-15
assert predict(packet,[dict(observed[0],saturated=True)],"absorbed_W")["status"]=="unresolved"
assert predict(packet,[dict(observed[0],value_W=.01)],"absorbed_W")["status"]=="inconsistent"
print("Opposed predicted absorption W",[lo1,hi1],[lo,hi])

from os_photonics.opposed import grid_change

other = sample_opposed(dict(fixed,device=dict(fixed["device"],pml_cells=8)))
full = grid_change(packet,other,"backward_W")
conditional = grid_change(packet,other,"backward_W",observed)
assert 2.72e-9<full["peak_absolute_W"]<2.74e-9
low,high = conditional["change_W"]
assert 1e-9<low<=1.15104e-9 and 1.15102e-9<=high<1.2e-9
phase = full["moments"][1]
device = dict(fixed,device=dict(fixed["device"],pml_cells=8))
def at_peak(q):
    return solve(dict(q,opposed_pupil=[dict(range_deg=[-45,45],amplitude=phase)]))["result"]
witness = at_peak(device)["backward_out_W"]-at_peak(fixed)["backward_out_W"]
assert abs(witness-full["peak_absolute_W"])<1e-13
try:
    grid_change(packet,dict(other,device=dict(device,power_W=2.)),"forward_W")
except ValueError:
    pass
else:
    raise AssertionError("different illumination for grid comparison")
print("PML receiver change W",full["change_W"],conditional["change_W"])

# Preserve the physical padding and PML widths. Refit the two readings,
# reserving the forward aperture as a third observation.
fine_case = {"task":"linefocus","source":"synthetic","power_W":0.001,"length_y_m":0.000001,"center_m":[0,0,0],"device":{"wavelength_nm":532,"pitch_nm":15,"indices":[[[1.3,0.04],[1.3,0.04]],[[1.3,0.04],[1.3,0.04]],[[1.2,0.01],[1.2,0.01]],[[1.2,0.01],[1.2,0.01]]],"polarization":"TM","padding_cells":4,"pml_cells":10},"pupil":[{"range_deg":[-45,45],"amplitude":[1,0]}],"collection_deg":[-20,20],"opposed_pupil":[{"range_deg":[-45,45],"amplitude":[1,0]}]}
refined = sample_opposed(fine_case)
same = grid_change(packet,refined,"absorbed_W",observed)
assert -130e-9<same["change_W"][0]<=-123.6e-9<=same["change_W"][1]<-120e-9
refit = predict(refined,observed,"collected_W")
assert refit["range_W"][0]>mean["collected_W"]+3e-9
third = dict(source="synthetic withheld aperture",channel="collected_W",
             value_W=mean["collected_W"],error_W=1e-9,saturated=False)
assert predict(packet,observed+[third],"absorbed_W")["status"]=="compatible"
assert predict(refined,observed+[third],"absorbed_W")["status"]=="inconsistent"
print("Spatial comparison W",same["change_W"],refit["range_W"],third["value_W"])


from os_photonics.opposed import efficiency

monitor = dict(source="synthetic incident monitor",value_W=.001,error_W=1e-7,saturated=False)
fit = efficiency(packet,observed,"absorbed_W",monitor)
# At each corner invert both outgoing readings and the incident monitor.
# All eight solutions lie inside the disk. The fraction is multi-affine
# in reciprocal incident power and in the two outgoing readings.
corners = []
for scale in (.9999,1.0001):
    for p in (-1,1):
        for q in (-1,1):
            f = (observed[0]["value_W"]+p*1e-9)/scale-packet["forward_W"][0]
            b = (observed[1]["value_W"]+q*1e-9)/scale-packet["backward_W"][0]
            det = bx*cy-by*cx
            x,y = (cy*f-by*b)/det,(bx*b-cx*f)/det
            assert math.hypot(x,y)<1
            corners.append(average_opposed(packet,[x,y],source="corner")["absorbed_W"]/.001)
assert max(abs(a-b) for a,b in zip(fit["fraction"],[min(corners),max(corners)]))<1e-12
held = observed+[third]
for model in (packet,refined):
    ans = efficiency(model,held,"absorbed_W",monitor)
    for moment,w in zip(ans["moments"],ans["incident_W"]):
        check = average_opposed(model,moment,source="witness")
        assert abs(w-.001)<=1e-7+1e-15
        for obs,k in zip(held,["forward_out_W","backward_out_W","collected_W"]):
            assert abs(check[k]*w/.001-obs["value_W"])<1.00001e-9
assert efficiency(refined,held,"absorbed_W",dict(monitor,error_W=1e-8))["status"]=="inconsistent"
assert efficiency(packet,held,"absorbed_W",dict(monitor,value_W=0))["status"]=="unresolved"
conflict = [observed[0],dict(observed[0],value_W=observed[0]["value_W"]+5e-9)]
assert efficiency(packet,conflict,"absorbed_W",monitor)["status"]=="inconsistent"
print("Shared monitor fractions",fit["fraction"],ans["fraction"],ans["incident_W"])

fan_case = {"task":"pulse","stack":{"angle_deg":60,"substrate_n":1,"polarization":"s","layers":[{"n":1,"thickness_nm":2997.92458}]},"omega0_rad_fs":3,"domega_rad_fs":0.07853981633974483,"amplitudes":[[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0]],"gates_fs":[[17.5,22.5]],"fan":{"source":"synthetic","rays":[{"angle_deg":60,"weight":3},{"angle_deg":0,"weight":1}],"x_nm":5192.557689819587}}
fan_result = solve(fan_case)
assert json.loads(subprocess.check_output([sys.executable,"-m","os_photonics"],
                  input=json.dumps(fan_case),text=True))==fan_result
plane = fan_result["result"]
fan = plane["fan"]
assert plane["transmitted"]["peak_time_fs"]==5 and fan["received"]["peak_time_fs"]==20
assert abs(fan["received"]["energy_J_m"]/plane["incident"]["energy_J_m"]-.625)<1e-12
print("Translated angular mode",fan["received"]["peak_time_fs"],fan["received"]["gates"])

grating_fan = {"task":"pulse","stack":{"substrate_n":1,"polarization":"s"},"omega0_rad_fs":3,"domega_rad_fs":0.07853981633974483,"amplitudes":[[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0],[1e-8,0]],"gates_fs":[[17.5,22.5]],"fan":{"source":"synthetic ±1","x_nm":250,"rays":[{"kx_rad_um":6.283185307179586,"weight":1},{"kx_rad_um":-6.283185307179586,"weight":1}]}}
null = solve(grating_fan)["result"]
assert null["fan"]["status"]=="dark_or_unresolved"
center_angle = math.degrees(math.asin(2*math.pi*299.792458/3000))
rays = [dict(angle_deg=a,weight=1) for a in (center_angle,-center_angle)]
frozen = solve(dict(grating_fan,fan=dict(grating_fan["fan"],rays=rays)))["result"]
leak = frozen["fan"]["received"]["energy_J_m"]/frozen["incident"]["energy_J_m"]
assert abs(leak-.03556647680363)<1e-12
print("Frozen angle leakage",leak)


plane = by_name["portplane"]
assert len(plane["fit"]["regions"])==2
remaining, = plane["validated"]["regions"]
assert max(abs(a-b) for a,b in zip(remaining["witness_nm"],[-200,1100]))<1e-5
print("Port positions nm",remaining["witness_nm"])
def calibrated_positions():
    q = json.loads(json.dumps(examples["portplane"]))
    row = q["holdout"][0]
    row["beta_error_rad_m"] = [.01*b for b in row["beta_rad_m"]]
    bounds = solve(q)["result"]["validated"]["regions"][0]["bounds_nm"]
    assert abs(bounds[0][0]+203.9604)<.001 and abs(bounds[1][1]-1104.0404)<.001
    device = dict(wavelength_nm=600, period_nm=700, period_y_nm=400, layers=[
        dict(indices=[[1.5], [1]], thickness_nm=70),
        dict(indices=[[1, 2]], thickness_nm=70, shift_x_nm=335)])
    inputs = [dict(side="front", m=m, n=0, polarization="s", power_W=0.0005)
              for m in (0, 1)]
    select = dict(metric="pair_power", tolerance=0.005, compare_harmonics=2,
                  outputs=[dict(side="rear", m=0, n=0, polarization="s")],
                  pair=dict(inputs=inputs, coherence=[0, 0.6], radius=0.4),
                  drift=dict(method="translation", half_span_nm=[350, 30]))
    request = dict(task="crossedgap", source="synthetic", device=device,
                   gap_nm=50, atol=0.001, select=select)
    s = solve(request)["result"]["selection"]
    r = s["drift"]["refinement"]
    assert abs(r["mean"]["nominal_W"]*1e6-417.813)<.002
    assert abs(r["std_W"]*1e6-98.846)<.002
    assert abs(r["combined"]["worst_W"]*1e6-149.663)<.002
    print("Calibrated port and grating positions",bounds,r["combined"]["worst_W"])

calibrated_positions()

gauge = by_name["portgauge"]
assert gauge["status"]=="compatible" and gauge["max_residual"]<1e-12
assert gauge["phase_product_identifiable"]==[[False,True],[True,False]]
assert gauge["components"][0]["freedom"]=="continuous"


weak_plate = {"wavelength_nm":600,"substrate_n":1,"exit_n":1.5,"polarization":"s","layers":[{"n":[1,1e-18],"thickness_nm":600}],"substrate_thickness_nm":75,"coherence":0.6,"depth_cells":9,"depth_sections":True,"task":"backside"}
weak = solve(weak_plate)["result"]
assert abs(weak["front_A"]/(4*math.pi*1e-18)-1.04)<1e-12
assert abs(weak["depth"]["moment_nm"]/(4*math.pi*1e-18)-(390-.24*600/(4*math.pi)))<1e-9
print("Weak plate absorption and first moment nm",weak["front_A"],weak["depth"]["moment_nm"])

critical = solve(dict(task="film",wavelength_nm=600,incident_n=1.5,substrate_n=1,
                angle_deg=math.degrees(math.asin(2/3)),polarization="p",critical_exit=True))["result"]
assert critical["T"]==0 and critical["t_phase_rad"] is None
assert abs(critical["grazing"]["Ez"][0]+9/math.sqrt(5))<1e-12
print("Grazing exit",critical["grazing"])

beam_shift = by_name["criticalbeam"]
assert beam_shift["status"]=="sampled" and abs(beam_shift["above_critical"]-.5)<1e-10
assert abs(beam_shift["shift_nm"]-2056.41974)<.001
print("Finite critical s beam",beam_shift["R"],beam_shift["shift_nm"])

resonant_beam = solve(dict({"task":"criticalbeam","source":"synthetic","stack":{"incident_n":1.5,"substrate_n":1,"wavelength_nm":600,"polarization":"s","angle_deg":48,"layers":[{"n":1,"thickness_nm":2000},{"n":1.6,"thickness_nm":328.9436791166706}]},"waist_nm":30000,"panels":64},turn_budget=1024,receivers_nm=[430,75000]))["result"]
assert resonant_beam["status"]=="unresolved"
proof = resonant_beam["winding"]
assert proof["status"]=="enclosed" and 1.036<proof["turns"]<1.037
print("Guided reflection",proof)

nearby,at_centroid = proof["receivers"]
assert nearby["power"][0]>.9 and at_centroid["power"][1]<.012
assert nearby["power"][0]>.985
assert -6900<nearby["competitive_nm"][0]<-6800
assert 7700<nearby["competitive_nm"][1]<7800
assert at_centroid["competitive_nm"] is None


# Matched weak TE medium. Two x probes each average a complete fringe.
import math
from os_photonics.strip_temperature import optical_surface, surface
pair_q = json.loads('{"task":"crystalheat","source":"synthetic symmetric orders","wavelength_nm":600,"period_nm":1200,"stack":{"layers":[{"axis":[0,0,1],"n_o":[1,1e-18],"n_e":1,"thickness_nm":600}],"substrate_n":1},"orders":[{"m":-1,"normal_W_m2":100000000,"jones":[[0,0],[1,0]]},{"m":1,"normal_W_m2":100000000,"jones":[[0,0],[1,0]]}],"volume":{"shape":[2,1],"length_y_m":0.001,"center_m":[0,0,0],"loss_atol":1e-10},"integral":true,"surface_kernel":true,"intervals":4}')
pair_out = json.loads(subprocess.check_output([sys.executable,"-m","os_photonics"],
                   input=json.dumps(pair_q),text=True))["result"]
opt = dict(probes=8,bath_K=300.,k_W_mK=1.)
fine = optical_surface(pair_out,**opt)
box = surface(pair_out["volume"],**opt)
H = 600e-9
Q = 2e8*4*math.pi*1e-18/(H*math.sqrt(.75))
k = 2*math.pi/H
amplitude = Q*(1-1/math.cosh(k*H))/k**2
for r in (fine,box):
    assert abs(r["mean_rise_K"]/(Q*H**2/2)-1)<1e-10
    assert r["temperature_K"]==[300.]*8
assert max(map(abs,box["modulation_K"]))<1e-28
assert abs(fine["modulation_K"][0]/amplitude-2/math.pi)<1e-10
assert abs(fine["modulation_K"][1]/amplitude+2/math.pi)<1e-10
print("Optical weak surface K",fine["mean_rise_K"],fine["modulation_K"][:2])

from os_photonics.spectra import read_spectrum
bounded_csv = Path(__file__).resolve().parents[1] / "examples" / "bounded_plate.csv"
options = dict(source="synthetic", specimen="plate", instrument="spec", kind="synthetic",
               wavelength_unit="um", power_unit="percent", passive_bounds=True)
table = read_spectrum(bounded_csv, **options)
wire = subprocess.check_output([sys.executable,"-m","os_photonics.spectra",str(bounded_csv),
      "--passive-bounds","--source","synthetic","--specimen","plate","--instrument","spec",
      "--kind","synthetic","--wavelength-unit","um","--power-unit","percent"],text=True)
assert json.loads(wire)==table and table["rows"][0]["abs_error_T"]==.01
rays = [dict(wavelength_nm=532,angle_deg=45,polarization=p,power_W=w,band="pump")
        for p,w in (("s",3),("p",1))]
rays.append(dict(wavelength_nm=580,angle_deg=45,polarization="s",power_W=1,band="signal"))
bounded = solve(dict(task="beam",spectrum=table,rays=rays,source="synthetic"))["result"]
for name,expected in (("pump",[.2,.6]),("signal",[0,.07])):
    measured = bounded["bands"][name]["unaccounted_W"]
    assert max(abs(x-y) for x,y in zip(measured,expected))<1e-10
assert bounded["heat"] is None
with TemporaryDirectory() as tmp:
    bad = Path(tmp)/"test.csv"
    for a,b in (("abs_error_T","sigma_T"),("95,,2","95,,"),("95,,2","105,,2")):
        bad.write_text(bounded_csv.read_text().replace(a,b))
        try:
            read_spectrum(bad,**options)
        except ValueError:
            continue
        raise AssertionError("invalid bounded table")
print("Supplier power remainder",bounded["bands"]["pump"]["unaccounted_W"])

comparison = dict(numerator="pump",denominator="other",channel="T")
shared = dict(table,comparison=comparison)
two = rays[:2]+[dict(r,band="other",power_W=w) for r,w in zip(rays,(2.5,1.5))]
def compare_beams(test):
    return solve(dict(task="beam",source="synthetic",spectrum=shared,rays=test))["result"]["comparison"]

result = compare_beams(two)
assert max(abs(v-w) for v,w in zip(result["ratio"],(2/3,1.2)))<1e-12
assert result["min"]["witness"][0]["sp"]==[0,.9]
assert compare_beams(two[:2]+[dict(two[2],wavelength_nm=900)])["ratio"] is None
both = two+[dict(rays[2],band=band,power_W=w) for band,w in (("pump",.1),("other",.8))]
expected = [(.9+2*x+.1*y)/(1.35+x+.8*y) for x in (0,.9) for y in (.93,.97)]
answer = compare_beams(both)
assert abs(answer["min"]["value"]-min(expected))<1e-12
assert abs(answer["max"]["value"]-max(expected))<1e-12
print("Shared response ratios",result["ratio"],answer["ratio"])

scaled = json.loads('{"source":"synthetic","spectrum":{"kind":"synthetic","source":"table","rows":[{"polarization":"unpolarized","angle_deg":45,"wavelength_nm":532,"R":0,"T":0.45,"abs_error_R":0,"abs_error_T":0},{"wavelength_nm":580,"angle_deg":45,"polarization":"s","R":0.6,"abs_error_R":0}],"common_scale":{"source":"synthetic","range":[0.8,1.2]},"passive_bounds":true},"rays":[{"polarization":"s","angle_deg":45,"wavelength_nm":532,"band":"pump","power_W":1},{"polarization":"s","angle_deg":45,"wavelength_nm":580,"band":"pump","power_W":1}],"task":"beam"}')
peak = solve(scaled)["result"]["bands"]["pump"]["peaks"]["transmitted"]
assert abs(peak["scale"]-10/9)<1e-8
assert 4/3<=peak["upper_W"]<4/3+1e-9
shared["common_scale"] = scaled["spectrum"]["common_scale"]
joint_scale = solve(dict(task="beam",source="synthetic",spectrum=shared,rays=two))["result"]
limit = joint_scale["calibration"]["feasible_upper"]
# The unused row at 580 nm also constrains this instrument's scale.
assert abs(limit[0]-1/.93)<1e-9
assert max(abs(v-w) for v,w in zip(joint_scale["comparison"]["ratio"],(2/3,1.2)))<1e-10
print("Common scale",peak,limit)

from os_photonics.power_feedback import bound
limits = dict(wavelength_nm=532,angle_deg=45,polarization="s",rear_R=.64,source="synthetic mirror")
assert bound(table,**limits)["status"]=="uncovered"
direct_rows = [dict(wavelength_nm=532,angle_deg=45,polarization="s",
                    R=.04,abs_error_R=0,T=.5,abs_error_T=.3)]
record = dict(source="synthetic port powers",kind="synthetic",passive_bounds=True,rows=direct_rows)
result = bound(record,**limits)
assert abs(result["transmission"][0]-.02592)<1e-12
assert abs(result["transmission"][1]-.675)<1e-12
assert abs(result["maximum"]["front_T"]-.3)<1e-12
models = [dict(task="ports",wavelength_nm=532,basis="s",sections=result[k]["sections"])
          for k in ("minimum","maximum")]
for item,t in zip(solve(models),result["transmission"]):
    out = item["result"]
    assert out["passive"] and abs(abs(complex(*out["outgoing"][1]))**2-t)<1e-12
# A lossless symmetric etalon can transmit unity at matched reflectances.
only = dict(direct_rows[0],R=.64,T=.36,abs_error_T=0)
assert abs(bound(dict(record,rows=[only]),**limits)["transmission"][1]-1)<1e-12
print("Power-only feedback",result["transmission"])

import cmath
for mu,expected in ((0.,(.072,.31004784689)),(.3,(.06601691641,.36396921157)),
                    (.9,(.0324,.57303594982))):
    envelope = bound(record,coherence=mu,**limits)
    for name,known in zip(("minimum","maximum"),expected):
        v = envelope[name]
        assert abs(v["fraction"]-known)<2e-9
        # Direct average of complex round trips on a wrapped-Cauchy phase grid.
        drive = v["sections"][0]["S"]
        a,t,b = drive[0][0][0],drive[0][1][0],drive[1][1][0]
        assert (1-a*a-t*t)*(1-b*b-t*t)-t*t*(a+b)**2>=-1e-12
        total = 0.
        for j in range(512):
            z = cmath.exp(2j*math.pi*j/512)
            density = (1-mu*mu)/abs(1-mu*z)**2
            total += density*abs(.6*t/(1-.8*z*b))**2/512
        assert abs(total-v["fraction"])<1e-11
    print("Partial return",mu,envelope["transmission"],envelope["minimum"]["back_R"])

for mu,low,high in ((0.,.04984615385,.36142914061),(.3,.03903614458,.45441163183),
                    (1.,.02592,.675)):
    out = bound(record,coherence=mu,phase_model="first_moment",**limits)
    for name,target in zip(("minimum","maximum"),(low,high)):
        v = out[name]
        atoms = v["phase_atoms"]
        assert abs(sum(p*complex(x,y) for p,x,y in atoms)-mu)<1e-12
        assert abs(sum(p for p,x,y in atoms)-1)<1e-12
        assert all(abs(x*x+y*y-1)<1e-12 for p,x,y in atoms)
        front = v["sections"][0]["S"]
        t,r = front[0][1][0],front[1][1][0]
        replay = sum(p*abs(.6*t/(1-.8*r*complex(x,y)))**2 for p,x,y in atoms)
        assert abs(replay-v["fraction"])<1e-11 and abs(replay-target)<2e-9
    print("First phase moment",mu,out["transmission"])

# Four nonorthogonal absorption channels, including a tilted fourth one.
crystal = json.loads('{"task":"crystalheat","stack":{"layers":[{"thickness_nm":180,"oriented_lorentz":{"source":"synthetic","valid_nm":[480,700],"epsilon_inf":2.25,"terms":[{"axis":[1,0,0],"term":[0.02,515,0.08]},{"axis":[1,1,0],"term":[0.04,620,0.12]},{"axis":[0,0,1],"term":[0.03,580,0.1]},{"axis":[1,-1,1],"term":[0.07,550,0.15]}]}}],"substrate_n":1.52},"wavelength_nm":532,"period_nm":1200,"source":"synthetic crystal","orders":[{"m":-1,"jones":[[0,0],[1,0]],"normal_W_m2":50000000},{"m":1,"jones":[[1,0],[0,0]],"normal_W_m2":50000000}],"volume":{"shape":[16,8],"length_y_m":0.00001,"center_m":[0,0,0],"loss_atol":0.00001},"intervals":32}')
heat = solve(crystal)["result"]
exact_heat = solve(dict(crystal,integral=True))["result"]
assert abs(exact_heat["layers"][0]["volume_error"])<1e-12
assert max(abs(x-y) for x,y in zip(heat["volume"]["power_W"],exact_heat["volume"]["power_W"]))<2e-12
assert abs(heat["layers"][0]["volume_error"]) < 2e-10
assert abs(heat["volume"]["total_W"] - .0012*heat["layers"][0]["flux_A"]) < 1e-12
resonant = dict(crystal["stack"],task="oblique",wavelength_nm=532,angle_deg=35,
                excitation=dict(source="synthetic",jones=[[1,0],[0,0]],fields=True,
                                integral=True,intervals=8))
field = solve(resonant)["result"]["profile"]
layer = field["layers"][0]
assert abs(field["A"]-layer["volume_A"])<1e-12
assert abs(field["A"]-.24646840313144)<1e-10
for point in layer["planes"]:
    E = [complex(*v) for v in point["E"]]
    density = 0.
    for entry in crystal["stack"]["layers"][0]["oriented_lorentz"]["terms"]:
        axis = entry["axis"]
        f,w0,g = entry["term"]
        ratio = w0/532
        chi = f/(1-ratio**2-1j*g*ratio)
        density += chi.imag*abs(sum(x*y for x,y in zip(axis,E)))**2/sum(x*x for x in axis)
    assert abs(density*2*3.141592653589793/532-point["absorption_per_nm"])<1e-14
print("Oriented crystal",heat["volume"]["total_W"],field["A"],layer["volume_A"])

for wavelength,dominant in ((532,0),(620,1)):
    resolved = dict(resonant,wavelength_nm=wavelength,
                    excitation=dict(resonant["excitation"],oscillator_integrals=True))
    row = solve(resolved)["result"]["profile"]["layers"][0]
    parts = row["oscillator_A"]
    assert parts.index(max(parts))==dominant and abs(row["partition_error"])<1e-12
    assert abs(sum(parts)-row["A"])<1e-12
    sampled = solve(dict(resolved,excitation=dict(resonant["excitation"],intervals=128)))
    planes = sampled["result"]["profile"]["layers"][0]["planes"]
    for k,expected in enumerate(parts):
        samples = [abs(complex(*point["loss_channels"][k]))**2 for point in planes]
        estimate = sum(x*(1 if j in (0,128) else 4 if j%2 else 2) for j,x in enumerate(samples))
        assert abs(estimate*2*3.141592653589793*180/(wavelength*3*128)-expected)<1e-10
    print("Oscillator absorption",wavelength,parts)

from os_photonics.oscillator_heat import bound as heat_limits
from pathlib import Path as CasePath
cal = json.loads((CasePath(__file__).resolve().parents[1]/"examples"/"oscillator_heat.json").read_text())
one = heat_limits(dict(cal,readings=cal["readings"][:1]))
two = json.loads(subprocess.check_output([sys.executable,"-m","os_photonics.oscillator_heat"],
                                          input=json.dumps(cal),text=True))
assert one["heat_W"][0]<3e-6 and one["heat_W"][1]>18e-6
assert 5.635e-6<two["heat_W"][0]<5.73320248e-6<two["heat_W"][1]<5.831e-6
for value,(x,y) in zip(two["heat_W"],two["fractions_at_limits"]):
    for obs,coeff in zip(cal["readings"],two["group_absorption"]):
        a,b = coeff["absorption_W"]
        l,h = obs["heat_W"]
        assert l-1e-18<=x*a+y*b<=h+1e-18
    a,b = two["group_absorption"][-1]["absorption_W"]
    assert abs(x*a+y*b-value)<1e-18
assert heat_limits(dict(cal,readings=[dict(cal["readings"][0],heat_W=[1.,1.])]))["status"]=="incompatible"
print("Two local heat fractions",one["heat_W"],two["heat_W"])

# Coincident equal resonances can exchange their heat fractions invisibly.
same = json.loads(json.dumps(cal))
osc = same["stack"]["layers"][0]["oriented_lorentz"]["terms"]
osc[:] = [osc[0],osc[0]]
same["groups"] = [0,1]
same["readings"] = []
a,b = heat_limits(same)["group_absorption"][0]["absorption_W"]
assert a==b and a>0
same["readings"] = [dict(same["target"],heat_W=[a-1e-16,a+1e-16],saturated=False)]
limits = heat_limits(same)
assert all(
    abs(x+y-1)<1e-9 and abs(x-y)>.99 for x,y in limits["fractions_at_limits"])

for slope,expected in ((.0001,5.91204254),(.00025,6.03403301)):
    trial = heat_limits(dict(cal,max_change_per_nm=[slope,slope]))
    assert abs(trial["heat_W"][1]*1e6-expected)<1e-6
    for limit,profile in zip(trial["heat_W"],trial["profiles_at_limits"]):
        by_line = {p["wavelength_nm"]:p["fractions"] for p in profile}
        for p,q in zip(profile,profile[1:]):
            for x,y in zip(p["fractions"],q["fractions"]):
                assert abs(x-y)<=slope*(q["wavelength_nm"]-p["wavelength_nm"])+1e-14
        for index,record in enumerate(trial["group_absorption"]):
            x,y = by_line[record["wavelength_nm"]]
            a,b = record["absorption_W"]
            if index==2:
                assert abs(a*x+b*y-limit)<1e-18
            else:
                lo,hi = cal["readings"][index]["heat_W"]
                assert lo-1e-18<=a*x+b*y<=hi+1e-18
    print("Heat fraction slope",slope,trial["heat_W"])

# Both measurements can independently reach a remote target yet are
# incompatible with each other over a 1 nm interval.
first = dict(cal["readings"][0],heat_W=[0.,0.])
next_line = dict(first,wavelength_nm=533,heat_W=[10e-6,20e-6])
conflict = dict(cal,readings=[next_line,first],max_change_per_nm=[.03,.03])
assert heat_limits(conflict)["status"]=="incompatible"
for obs in conflict["readings"]:
    assert heat_limits(dict(conflict,readings=[obs]))["status"]=="bounded"

# Same wavelength, two independent polarization controls and a p holdout.
def control(jones,center):
    return dict(cal["target"],jones=jones,saturated=False,
                heat_W=[(center-.1)*1e-6,(center+.1)*1e-6])
s_pol = control([[0,0],[1,0]],3.967618893)
mixed_pol = control([[.8,0],[.6,0]],5.369557114)
def local(rows):
    return heat_limits(dict(cal,readings=rows,max_change_per_nm=[.01,.01]))
duplicate = local([s_pol,s_pol])
polar = local([mixed_pol,s_pol])
assert duplicate["heat_W"][1]>6e-6 and polar["heat_W"][1]<6e-6
assert abs(polar["heat_W"][1]*1e6-5.944359026)<1e-7
assert abs(polar["heat_W"][0]*1e6-5.522045934)<1e-7
assert local([s_pol,dict(mixed_pol,jones=s_pol["jones"])])["status"]=="incompatible"
for value,(x,y) in zip(polar["heat_W"],polar["fractions_at_limits"]):
    assert abs(100*(.029590719815064347*x+.16829724476786112*y)-value*1e6)<1e-10
    for entry,obs in zip(polar["group_absorption"],[mixed_pol,s_pol]):
        assert obs["jones"]==entry["jones"]
        a,b = entry["absorption_W"]
        l,h = obs["heat_W"]
        assert l-1e-16<=x*a+y*b<=h+1e-16
print("Polarization control",duplicate["heat_W"],polar["heat_W"])

scan = heat_limits(dict(cal,readings=[mixed_pol,s_pol],all_polarizations=True))
assert scan["heat_W"][1]<5.96e-6<scan["polarization"]["max"]["heat_W"]
for key,expected in (("min",3.82412671),("max",5.98395416)):
    end = scan["polarization"][key]
    assert abs(end["heat_W"]*1e6-expected)<1e-7
    x,y = end["fractions"]
    direct = dict(cal["stack"],task="oblique",wavelength_nm=580,
                  excitation=dict(source="synthetic",jones=end["jones"],intervals=16,
                                  integral=True,oscillator_integrals=True))
    powers = solve(direct)["result"]["profile"]["layers"][0]["oscillator_A"]
    assert abs(1e-4*(x*powers[0]+y*sum(powers[1:]))-end["heat_W"])<1e-16
print("All polarization limits",scan["polarization"])

def capped(nominal,limit):
    trial = heat_limits(dict(cal,readings=[mixed_pol,s_pol],jones=nominal,
                             max_orthogonal_fraction=limit))
    for key in ("min","max"):
        endpoint = trial["polarization"][key]
        state = endpoint["jones"]
        overlap = sum(complex(*a).conjugate()*complex(*b) for a,b in zip(nominal,state))
        assert abs(1-abs(overlap)**2-endpoint["orthogonal_fraction"])<1e-12
        assert endpoint["orthogonal_fraction"]<=limit+1e-14
        x,y = endpoint["fractions"]
        direct = dict(cal["stack"],task="oblique",wavelength_nm=580,
                      excitation=dict(source="synthetic",jones=state,intervals=16,
                                      integral=True,oscillator_integrals=True))
        powers = solve(direct)["result"]["profile"]["layers"][0]["oscillator_A"]
        assert abs(1e-4*(x*powers[0]+y*sum(powers[1:]))-endpoint["heat_W"])<1e-16
    return trial["polarization"]["max"]["heat_W"]

tight = capped(cal["jones"],.0001)
wide = capped(cal["jones"],.001)
assert tight<5.96e-6<wide
assert abs(wide*1e6-5.96058122)<1e-7
ellipse = [[.6,0],[0,.8]]
assert capped(ellipse,0)<capped(ellipse,.01)
print("Orthogonal fraction",tight,wide)

def cone(weights):
    return heat_limits(dict(cal,readings=[mixed_pol,s_pol],
                            target=dict(cal["target"],angular_weights=weights)))

spread = cone([[20,1],[50,1]])
assert abs(spread["heat_W"][1]*1e6-6.090088984)<1e-7
assert polar["heat_W"][1]<6e-6<spread["heat_W"][1]
assert cone([[50,3],[20,3]])["heat_W"]==spread["heat_W"]
backward = cone([[-35,1]])
assert backward["heat_W"][1]>8e-6
print("Crystal incidence",polar["heat_W"],spread["heat_W"],backward["heat_W"])

cubes = dict(task="cubewave",wavelength_nm=532,pitch_nm=40,cells=[
    dict(ijk=[0,0,0],oriented_lorentz=crystal["stack"]["layers"][0]["oriented_lorentz"]),
    dict(ijk=[1,-1,0],n=[1.65,.01])])
for selection,expected in (([],136.398090975),([[0,0,0]],140.732334519),
                           ([[0,0,0],[1,-1,0]],142.096169387)):
    result = solve(dict(cubes,refine_ijk=selection))["result"]
    assert result["status"]=="computed" and abs(result["balance_error_nm2"])<1e-9
    cell = result["moments"][0]
    assert abs(sum(cell["oscillator_nm2"])-cell["absorption_nm2"])<1e-10
    assert abs(result["absorption_nm2"]-expected)<1e-6
    print("3D oriented loss",selection,result["absorption_nm2"],cell["oscillator_nm2"])

refined_A = result["absorption_nm2"]
screen = solve(dict(cubes,spatial_check=True,absorption_goal=True))["result"]
spatial = screen["diagnostics"]["spatial"]
assert spatial["status"]=="exceeds_tolerance"
assert spatial["goal"]["linear_solve_resolved"]
assert abs(spatial["goal"]["delta_nm2"]+screen["absorption_nm2"]-refined_A)<1e-9
assert abs(spatial["goal"]["closure_nm2"])<1e-10
port = dict(task="cubereceiver",axis=[0,0,1],x_axis=[1,0,0],distance_m=.001,
            size_m=[.0006,.0004],irradiance_W_m2=1000,reference_W=1e-12,nodes=4)
coarse_mode = solve(dict(port,device=dict(cubes,spatial_check=True,spatial_rtol=.2),
                         mode_goal=True))["result"]
fine_mode = solve(dict(port,device=dict(cubes,refine_ijk=[[0,0,0],[1,-1,0]])))["result"]
assert coarse_mode["status"]==fine_mode["status"]=="computed"
change = complex(*coarse_mode["mode_goal"]["change_sqrt_W"])
assert abs(change)>5e-10
assert abs(complex(*fine_mode["mode_sqrt_W"])-complex(*coarse_mode["mode_sqrt_W"])-change)<1e-20
print("Tensor cube objectives",spatial["estimated_relative_floor"],spatial["goal"],change)

sample_grid = json.loads((CasePath(__file__).resolve().parents[1]/"examples"/"cube_conversion.json").read_text())
mapped = solve(sample_grid)["result"]
assert mapped["status"]=="mapped" and max(map(abs,mapped["shift_m"]))<1e-21
part = mapped["conversion"]
assert abs(mapped["mapped_W"]-6.962088175e-9)<1e-17
assert abs(part["absorbed_W"]-mapped["total_W"]-part["total_other_W"])<1e-21
for i,(pieces,power) in enumerate(zip(part["absorbed_by_term_W"],mapped["source_power_W"])):
    fractions = part["fractions"][i//8]
    assert abs(sum(f*q for f,q in zip(fractions,pieces))-power)<1e-22
    assert abs(sum(pieces)-power-part["other_W"][i])<1e-22
for fraction in (0,1):
    conversion = dict(source="synthetic limits",fractions=[[fraction]*4,[fraction]])
    opt = dict(sample_grid["optical"],local_conversion=conversion,sheet_z_m=0)
    sheet = solve(opt)["result"]
    assert sheet["status"]=="projected"
    assert abs(sheet["heat"]["total_W"]-fraction*part["absorbed_W"])<1e-21
print("Cube energy W",part["absorbed_W"],mapped["total_W"],part["total_other_W"])

split_case = dict(source="synthetic two-cell control",absorbed_W=[1,1],total_W=1,
                  rise_K_per_W=[[4,1],[1,4]],probes=[dict(index=0,rise_K=[2,3],saturated=False)])
bounds = json.loads(subprocess.check_output([sys.executable,"-m","os_photonics.heat_split"],
                                             input=json.dumps(split_case),text=True))
assert bounds["minimum"]["peak_K"]==2.5 and bounds["maximum"]["peak_K"]==3.
from os_photonics.heat_split import peak
assert peak(dict(split_case,total_W=3))["status"]=="incompatible"
assert peak(dict(split_case,probes=[dict(saturated=True)]))["status"]=="unresolved"
flat = peak(dict(split_case,rise_K_per_W=[[2,2,1],[2,2,0]]))
assert flat["minimum"]["peak_K"]==flat["maximum"]["peak_K"]==2

# A local reading can force the total away from BOTH nominal endpoints.
inside = dict(source="synthetic",absorbed_W=[1,1],total_W=[.5,1.5],
              rise_K_per_W=[[4,1,2],[1,4,2]],
              probes=[dict(index=2,rise_K=[2,2],saturated=False)])
interior = peak(inside)
assert interior["minimum"]["peak_K"]==2.5 and interior["maximum"]["peak_K"]==4
assert all(peak(dict(inside,total_W=t))["status"]=="incompatible" for t in inside["total_W"])

plan = peak(dict(split_case,probes=[],candidates=[
    dict(index=0,error_K=.15),dict(weights=[[0,.5],[1,.5]],error_K=0)]))
assert abs(plan["scores"][0]["ambiguity_K"]-.3)<1e-14
assert plan["scores"][1]["ambiguity_K"]==1.5
try:
    peak(dict(split_case,candidates=[dict(weights=[[0,.9]],error_K=0)]))
except ValueError:
    pass
else:
    raise AssertionError("silent renormalization of uncovered sensor weight")

from os_photonics.heat_split import footprint
grid_box = dict(frame="bench",shape=[2,2,2],spacing_m=[2,1,1],origin_m=[-3,-1,0])
weights_box = footprint(grid_box,[-1.5,-1,.5],[.5,0,1.5])
assert weights_box==[[0,.125],[1,.375],[4,.125],[5,.375]]
try:
    footprint(grid_box,[-3.01,-1,0],[1,1,2])
except ValueError:
    pass
else:
    raise AssertionError("clipped footprint")

# Projected permittivity is an independently supplied tensor quantity.
from cmath import sqrt as csqrt
axes_case = json.loads((CasePath(__file__).resolve().parents[1]/"examples"/"directional_fit.json").read_text())
fit_axes = solve(axes_case)["result"]
assert fit_axes["status"]=="accepted"
fit_plate = solve(dict(task="oblique",wavelength_nm=580,substrate_n=1,
                  layers=[dict(oriented_lorentz=fit_axes["material"],thickness_nm=200)]))["result"]
# Independent scalar eigenpolarizations for the synthetic ±45 degree axes.
responses = []
for f in (.08,.02):
    index = csqrt(2.25+f/(1-(550/580)**2-.1j*550/580))
    responses.append(solve(dict(task="film",wavelength_nm=580,angle_deg=0,
        polarization="s",substrate_n=1,layers=[dict(n=[index.real,index.imag],thickness_nm=200)]))["result"])
r0,r1 = [complex(*v["r"]) for v in responses]
assert abs(complex(*fit_plate["r"][0][1])-(r0-r1)/2)<1e-10
assert abs(fit_plate["A"][0]-sum(v["A"] for v in responses)/2)<1e-10
print("Directional fit",fit_axes["strengths"],fit_plate["r"][0][1],fit_plate["A"][0])

def check_directional(data):
    out = solve(data)["result"]
    span = out["component_bounds"]["holdout"][0]["components"][1]
    # Both calibration directions constrain the SUM at half strength.
    for value,(x,y) in zip(span["range"],span["strengths"]):
        for row in data["observations"]:
            ratio = 550/row["wavelength_nm"]
            line = 1/(1-ratio**2-.1j*ratio)
            if row["split"]=="fit":
                strength = x if row["projection"]==[1,1,0] else (x+y)/2
                error = 2.25+strength*line-complex(*row["epsilon"])
                assert max(abs(error.real),abs(error.imag))<=.000100000001
            else:
                assert abs(y*line.imag-value)<1e-12
    return span["range"]
blind_input = dict(axes_case,observations=[v for v in axes_case["observations"]
                                          if v["projection"]!=[1,1,0]])
blind_range = check_directional(blind_input)
identified = check_directional(axes_case)
assert blind_range[0]==0 and blind_range[1]>.49
assert .0987<identified[0]<.09905<identified[1]<.0994
print("Directional ambiguity",blind_range,identified)

cross_fit = json.loads(json.dumps(axes_case))
cross_row = cross_fit["observations"][2]
cross_row.update(field_axis=[0,1,0],projection=[-1,0,0],epsilon=[0,-.3])
signed = solve(cross_fit)["result"]
assert signed["status"]=="accepted"
assert abs(signed["strengths"][0]-0.08)<1e-12
cross_row["epsilon"][1] = .3
swapped = solve(cross_fit)["result"]
assert swapped["status"]=="holdout_mismatch" and swapped["material"] is None
assert abs(swapped["strengths"][1]-.08)<1e-12
# Reflect the axes of the accepted plate to test the intensity ambiguity.
mirrored = json.loads(json.dumps(signed["material"]))
for term in mirrored["terms"]:
    term["axis"][0] *= -1
r_mirror = solve(dict(task="oblique",wavelength_nm=580,substrate_n=1,
                 layers=[dict(oriented_lorentz=mirrored,thickness_nm=200)]))["result"]["r"]
assert abs(complex(*r_mirror[0][1])+complex(*fit_plate["r"][0][1]))<1e-11
assert abs(complex(*r_mirror[0][1]))>.05
print("Opposite tensor sign",signed["strengths"],swapped["strengths"],r_mirror[0][1])

from os_photonics.crystal_analyzer import compare as reflected_readings
trial_path = CasePath(__file__).resolve().parents[1]/"examples"/"crystal_analyzer.json"
trial = json.loads(trial_path.read_text())
reference = json.loads(subprocess.check_output([sys.executable,"-m","os_photonics.crystal_analyzer"],
                                               input=json.dumps(trial),text=True))
assert reference["status"]=="compatible"
assert abs(reference["holdout"][0]["range_W"][0]*1e6-15.15902)<.0001
other = json.loads(json.dumps(trial))
for term in other["stack"]["layers"][0]["oriented_lorentz"]["terms"]:
    term["axis"][0] *= -1
reverse = reflected_readings(other)
assert reverse["status"]=="holdout_mismatch"
assert reverse["holdout"][0]["range_W"][1]<3.151e-6
# Opposite offsets each fit one observation but cannot both apply.
conflict = json.loads(json.dumps(trial))
conflict["readings"][-1]["range_W"]=[15.16e-6,15.18e-6]
conflict["readings"].append(dict(conflict["readings"][-1],range_W=[15.32e-6,15.34e-6]))
for j in [2,3]:
    subset = conflict["readings"][:2]+[conflict["readings"][j]]
    assert reflected_readings(dict(conflict,readings=subset))["status"]=="compatible"
joint = reflected_readings(conflict)
assert joint["status"]=="holdout_mismatch" and joint["calibration_deg"]==reference["calibration_deg"]
print("Calibrated reflection",reference,reverse["holdout"])

from math import pi, sin
# A normal air/glass surface has R=0.04 independent of input polarization.
def circular(hand,w=580):
    t = 2**-.5
    return dict(wavelength_nm=w,incidence_deg=0,incident_W=.001,jones=[[t,0],[0,hand*t]])
analyzer = dict(source="synthetic bare reflection",offset_deg=[-2,2],parallel=.9,leak=.01,
                stack=dict(layers=[],substrate_n=1.5))
quarter = dict(axis_deg=0,relative_phase_rad=pi/2)
def check_plate(parts,low,high):
    control = dict(circular(1),analyzer_deg=0,split="fit",saturated=False,
                   range_W=[18.199e-6,18.201e-6])
    observed = dict(components=parts,analyzer_deg=45,split="holdout",saturated=False,
                    range_W=[low*1e-6,high*1e-6])
    return reflected_readings(dict(analyzer,readings=[control,observed]))

bright = dict(circular(-1),retarder=quarter)
dark = dict(circular(1),retarder=quarter)
dark_result = check_plate([dark],.39,.45)
assert dark_result["status"]=="compatible"
assert check_plate([bright],.39,.45)["status"]=="holdout_mismatch"
l,h = dark_result["holdout"][0]["range_W"]
assert abs(l-.4e-6)<1e-16 and abs(h-(.4+35.6*sin(2*pi/180)**2)*1e-6)<1e-16
pair = [dict(bright,incident_W=.0005),dict(dark,incident_W=.0005,wavelength_nm=620)]
mix_plate = check_plate(pair,18.199,18.201)
assert mix_plate["status"]=="compatible"
assert all(abs(y-18.2e-6)<1e-16 for y in mix_plate["holdout"][0]["range_W"])
print("Quarter wave return",dark_result["holdout"],mix_plate["holdout"])

from math import cos
calibrated = reflected_readings(dict(trial,shared_gain=[.8,1.2]))
assert calibrated["status"]=="compatible"
prediction = calibrated["holdout"][0]
for value,expected,d,g in zip(prediction["range_W"],[15.02852,15.47920],
                               prediction["offsets_deg"],prediction["gains"]):
    assert abs(value*1e6-expected)<.0001 and .8<=g<=1.2
    for j,row in enumerate(trial["readings"]):
        t = (row["analyzer_deg"]+d)*pi/180
        ex,ey = [complex(*r[0]) for r in fit_plate["r"]]
        detected = .001*g*(.01*(abs(ex)**2+abs(ey)**2)+.89*abs(ex*cos(t)+ey*sin(t))**2)
        if j==2:
            assert abs(value-detected)<1e-16
        else:
            low,high = row["range_W"]
            assert low-1e-16<=detected<=high+1e-16

# Each of these observations alone could use its own gain.
shared = json.loads(json.dumps(trial))
shared.update(shared_gain=[.8,1.2],offset_deg=[0,0])
shared["readings"][0]["range_W"]=[12e-6,12.1e-6]
shared["readings"][1]["range_W"]=[4e-6,4.05e-6]
assert reflected_readings(shared)["status"]=="fit_mismatch"
print("Common analyzer gain",prediction)

# At Brewster incidence a 50/50 p,s input returns only s, R_s=25/169.
from math import atan, degrees
beam = dict(incident_W=.001,wavelength_nm=580,incidence_deg=degrees(atan(1.5)),
            jones=[[2**-.5,0],[2**-.5,0]],saturated=False,analyzer_deg=90)
total = .001*25/338
control = dict(trial,stack=dict(substrate_n=1.5,layers=[]),offset_deg=[0,0],
               shared_gain=[.8,1.2],readings=[
                   dict(beam,split="fit",range_W=[.99*total,1.008*total]),
                   dict(beam,split="holdout",port="complement",range_W=[.11*total,.112*total])])
result = reflected_readings(control)
assert result["status"]=="compatible"
assert all(abs(v/total-y)<1e-12 for v,y in zip(result["holdout"][0]["range_W"],[.11,.112]))
for a in [0,15,45,60,90]:
    rows = [dict(r,analyzer_deg=a,range_W=[0,.001]) for r in control["readings"]]
    rows.append(dict(rows[0],split="holdout"))
    check = reflected_readings(dict(control,shared_gain=[1,1],readings=rows))
    assert abs(sum(r["range_W"][0] for r in check["holdout"])/total-1)<1e-12
print("Brewster pair",result["holdout"])

# Public measured extract. Check signs and keep unreported entries missing.
import subprocess
import sys
from pathlib import Path
script = Path(__file__).resolve().parents[1]/"examples"/"res2.py"
report = subprocess.check_output([sys.executable,"-I",str(script)],text=True)
assert report.splitlines()[1].startswith("600 +0.001039 +0.000740 -0.000415 ")
assert all(float(line.split()[-1])>3e-5 for line in report.splitlines()[1:6])
assert "cross-block norm unavailable" in report
print(report)

from runpy import run_path
consistency = run_path(str(script))["consistency"]
# 45-degree half-wave plate swaps p and s. A mixture with identity
# partitions power, while a mixture of random retardances can shorten co.
assert consistency(0,0,1,-1,0,0)==(0,1,0,0)
assert consistency(0,0,1,.5,0,0)==(.75,.25,0,0)
assert consistency(0,0,0,0,1,-1)==(1,0,0,0)
assert consistency(0,0,0,0,0,0)==(0,0,0,0)

from os_photonics.partial_mueller import conversion
six = [-.118507,-.119546,-.991623,-.992363,.046003,-.046418]
measured = conversion(six,source="Zenodo 6205431 s5 o1 30 deg 600 nm")
assert measured["status"]=="unknown_error" and "cross_power_fraction" not in measured
assert abs(measured["minimum_l2"]-.0008470979888369)<1e-14
assert conversion(six,source="rounding only",radius=3e-6)["status"]=="incompatible"
def bounds(v,r):
    return conversion(v,source="synthetic",radius=r)["cross_power_fraction"]
assert bounds([0,0,1,.5,0,0],0)==[.25,.25]
assert bounds([0,0,0,0,0,0],0)==[0,1]
# Co = cross = .6, squared min distance at x = .5 equals .04.
# A radius sqrt(.05) gives .04 + 4*(x-.5)^2 <= .05.
l,h = bounds([0,0,1.2,0,0,0],.05**.5)
assert abs(l-.45)<1e-14 and abs(h-.55)<1e-14
assert abs(conversion([0,0,2,2,0,0],source="synthetic")["minimum_l2"]-2**.5)<1e-14
response = subprocess.check_output([sys.executable,"-I","-m","os_photonics.partial_mueller"],
    input=json.dumps(dict(elements=[0,0,1,1,0,0],source="synthetic",radius=.01)),text=True)
assert abs(json.loads(response)["cross_power_fraction"][1]-.01/2**.5)<1e-14
print("Six-element check",measured,response)

import cmath
from math import radians, sin, cos
load_case = dict(task="oblique",source="synthetic halfspace",angle_deg=56,
                 wavelength_nm=600,substrate_n=[3.7,.12])
for n1,n2 in [(1,3.7+.12j),(1.5,1+1e-7j),(1,.2+4j)]:
    wave = solve(dict(load_case,incident_n=n1,substrate_n=[n2.real,n2.imag]))["result"]
    theta = radians(56)
    kz = cmath.sqrt(n2*n2-(n1*sin(theta))**2)
    ci,ct = cos(theta),kz/n2
    rp = (n1*ct-n2*ci)/(n1*ct+n2*ci)
    rs = (n1*ci-n2*ct)/(n1*ci+n2*ct)
    for j,amp in enumerate([rp,rs]):
        assert abs(complex(*wave["r"][j][j])-amp)<2e-13
        assert abs(wave["substrate_A"][j]+abs(amp)**2-1)<2e-13
        assert wave["T"][j]>0 and wave["A"][j]==0

coating = dict(n_o=[1.6,.012],n_e=[1.95,.02],axis=[1,1,0],thickness_nm=82)
backing = dict(axis=[0,0,1],n_o=[3.7,.12],n_e=[3.7,.12],thickness_nm=20000)
infinite,finite = [x["result"] for x in solve([
    dict(load_case,layers=[coating]),dict(load_case,substrate_n=1,layers=[coating,backing])])]
assert max(finite["T"])<1e-20 and max(infinite["T"])>.9
for j in range(2):
    assert abs(infinite["substrate_A"][j]-finite["layer_A"][1][j])<1e-11
    assert abs(infinite["A"][j]-finite["layer_A"][0][j])<1e-11
    for i in range(2):
        assert abs(complex(*finite["r"][i][j])-complex(*infinite["r"][i][j]))<1e-11
print("Absorbing exit",infinite["substrate_A"],infinite["A"])

diagonal = measured["thresholds_l2"]
assert abs(diagonal["diagonal_single"]-.0009807683455842)<1e-14
assert diagonal["diagonal_single"]==diagonal["diagonal_mixture"]
assert abs(diagonal["single"]-diagonal["mixture"])<1e-14
# Equal incoherent mixture of two opposite diagonal retardances.
# Co = cross = 0. For one Jones map, co + cross must equal 1.
limits = conversion([0]*6,source="synthetic")["thresholds_l2"]
assert limits["mixture"]==limits["diagonal_mixture"]==0
assert abs(limits["single"]-1)<1e-14 and limits["diagonal_single"]==2**.5
swapped = conversion([0,0,1,-1,0,0],source="synthetic")["thresholds_l2"]
assert swapped["single"]==0 and abs(swapped["diagonal_single"]-2)<1e-14
print("Hypothesis distances",diagonal)

from os_photonics.substrate_depth import absorption as substrate_depth
from math import exp
depth_case = {"source":"synthetic","incident_W":0.001,"jones":[[0.6,0],[0,0.8]],"stack":{"substrate_n":[3.7,0.12],"angle_deg":56,"wavelength_nm":600,"layers":[{"thickness_nm":200,"oriented_lorentz":{"source":"synthetic two directions","epsilon_inf":2.25,"valid_nm":[500,620],"terms":[{"axis":[1,1,0],"term":[0.08,550,0.1]},{"axis":[1,-1,0],"term":[0.02,550,0.1]}]}}]},"edges_nm":[0,50,200,500]}
depth_out = substrate_depth(**depth_case)
assert abs(depth_out["tail_W"]-145.32020278518627e-6)<1e-13
assert abs(depth_out["closure_W"])<1e-14
stack = depth_case["stack"]
slices = [dict(backing,thickness_nm=d) for d in [50,150,300,20000]]
ref = solve(dict(stack,task="oblique",substrate_n=1,layers=stack["layers"]+slices,
                 excitation=dict(source="synthetic",jones=depth_case["jones"])))["result"]["profile"]
for observed,slab in zip(depth_out["bins_W"]+[depth_out["tail_W"]],ref["layers"][1:]):
    assert abs(observed-.001*slab["A"])<1e-13
# Normal incidence, exact penetration length. Preserve very thin intervals.
length = 600/(4*pi*.12)
thin = substrate_depth(**dict(depth_case,stack=dict(stack,layers=[],angle_deg=0),
                       edges_nm=[0,1e-14*length,length]))
assert abs(thin["bins_W"][0]/thin["substrate_W"]-1e-14)<1e-26
assert abs(thin["tail_W"]/thin["substrate_W"]-exp(-1))<1e-14
print("Substrate loss",depth_out)

delay_load = solve({"task":"pmd","solver":"oblique","wavelength_nm":600,"side":"R","relative_step":0.00001,"substrate_n":{"model":"lorentz","source":"synthetic","valid_nm":[500,700],"epsilon_inf":2,"terms":[[0.3,600,0.2]]}})["result"]
assert delay_load["status"]=="sampled"
assert all(abs(d-1.573049376276224)<1e-8 for d in delay_load["delay_extrema_fs"])
print("Resonant substrate return",delay_load["delay_extrema_fs"])

# Two incoherent maps (first and second input polarization separately)
# or a coherent retarder. Form Stokes outputs directly from fields.
def partial_check(maps):
    def stokes(p,s):
        a = [0.]*4
        for (x,y),(u,v) in maps:
            h,k=x*p+y*s,u*p+v*s
            z = h*k.conjugate()
            a = [a[0]+abs(h)**2+abs(k)**2,a[1]+abs(h)**2-abs(k)**2,
                 a[2]+2*z.real,a[3]+2*z.imag]
        return a
    P,S,D,C = [stokes(*j) for j in [(1,0),(0,1),(1,1),(1,-1j)]]
    matrix = [[1,(p-s)/(P[0]+S[0]),(d-p-s)/(P[0]+S[0]),(c-p-s)/(P[0]+S[0])]
              for p,s,d,c in zip(P,S,D,C)]
    for i in range(4):
        matrix[i][0]=(P[i]+S[i])/(P[0]+S[0])
    extracted = [matrix[i][j] for i,j in [(0,1),(1,0),(2,2),(3,3),(2,3),(3,2)]]
    length = sum(v*v for i,row in enumerate(matrix) for j,v in enumerate(row)
                 if (i<2)!=(j<2))**.5
    return [round(x,12) for x in extracted],length

for maps in [[((3**.5,1j),(1j,3**.5))],[((1,0),(1,0)),((0,1),(0,-1))]]:
    subset,length = partial_check(maps)
    interval = conversion(subset,radius=0,source="synthetic")["cross_block_norm"]
    assert interval[0]==0 and abs(interval[1]-length)<1e-12
    opposite = [((a,-b),(-c,d)) for (a,b),(c,d) in maps]
    subset2,zero = partial_check(maps+opposite)
    assert subset==subset2 and zero<1e-12
    print("Missing Mueller blocks",subset,interval)

subprocess.run([sys.executable,"-I",str(script.with_name("pulse_storage.py"))],check=True)

from os_photonics.partial_mueller import conversion
for values,minimum,diagonal_limit in [
        ([-.118507,-.119546,-.991623,-.992363,.046003,-.046418],.000531390418,.000531390418),
        ([-.116897,-.118181,-.991528,-.991236,.045461,-.046016],.000038401868,.000642),
        ([0,0,1,-1,0,0],0.,1.),
        ([1,1,1,1,0,0],1-2**-.5,1-2**-.5)]:
    thresholds = conversion(values,source="measurement replay and synthetic limits")["uniform_error_brackets"]
    for name,expected in (("mixture",minimum),("diagonal_mixture",diagonal_limit)):
        low,high=thresholds[name]
        assert low<=high and max(abs(low-expected),abs(high-expected))<1e-9
    print("Uniform error thresholds",thresholds)

subprocess.run([sys.executable,"-I",str(script.with_name("beam_transfer.py"))],check=True)

# Same material at three wavelength-dependent ports.
load_model = dict(source="synthetic damped resonance",valid_nm=[500,700],model="lorentz",
                  epsilon_inf=2,terms=[[.3,600,.2]])
spectrum_nm = [550,600,650]
def analytic_load(w):
    u = 600/w
    return cmath.sqrt(2+.3/(1-u*u-.2j*u))

def bare_power(w):
    n = analytic_load(w)
    return abs((1-n)/(1+n))**2

response = sum(bare_power(w) for w in spectrum_nm)/3
device = dict(layers=[],substrate_n=load_model)
rays = [dict(wavelength_nm=w,angle_deg=0,azimuth_deg=0,weight=1) for w in spectrum_nm]
pupil = solve(dict(task="pupilmix",source="synthetic",side="R",rays=rays,
                   device=dict(device,task="oblique")))["result"]
assert abs(pupil["matrix"][0][0]-response)<1e-12
assert abs(response-bare_power(600))>.01
illumination = [dict(incident_W=.001/3,incidence_deg=0,wavelength_nm=w,jones=[[1,0],[0,0]])
                for w in spectrum_nm]
readings = [dict(split=split,components=illumination,analyzer_deg=angle,saturated=False,
                 range_W=[.001*response*weight-1e-12,.001*response*weight+1e-12])
            for split,angle,weight in [("fit",0,.9),("holdout",90,.01)]]
comparison = dict(stack=device,source="synthetic",offset_deg=[0,0],parallel=.9,leak=.01,readings=readings)
assert reflected_readings(comparison)["status"]=="compatible"
for w in spectrum_nm:
    result = substrate_depth(**dict(depth_case,stack=dict(device,wavelength_nm=w)))
    assert abs(result["decay_per_nm"]-4*pi*analytic_load(w).imag/w)<1e-13
    assert abs(result["substrate_W"]/.001+bare_power(w)-1)<1e-12
try:
    solve(dict(device,wavelength_nm=701,task="oblique"))
except ValueError:
    pass
else:
    raise AssertionError("substrate extrapolated")
print("Three-line substrate",response,bare_power(600))

subprocess.run([sys.executable,"-I",str(script.with_name("spot_counts.py"))],check=True)

# Joint residual budget. Six zeros attain equal lengths r/2. A unit
# diagonal observation reaches s=1,y=1-r by transferring r/2.
for case,expected in [([0]*6,1.01),([0,0,1,1,0,0],.38),([0,0,1,-1,0,0],.38)]:
    answer = conversion(case,source="synthetic joint budget",radius=.1)
    assert abs(answer["cross_block_norm"][1]**2-expected)<1e-12
# Independent scan of corrected co length, taking the largest allowed
# cross length and projecting x to the feasible interval.
for c0,d0,r in [(.61,.13,.12),(.4,.16,.17),(.72,.37,.13),(.03,.46,.3)]:
    answer = conversion([0,0,c0+d0,c0-d0,0,0],source="synthetic",radius=r)
    best = 0.
    for tick in range(10001):
        c1 = tick/10000
        slack = r*r/2-(c1-c0)**2
        if slack<0:
            continue
        d1 = min(1-c1,d0+slack**.5)
        if d1<d0-slack**.5:
            continue
        x1 = min(1-c1,max(.5,d1))
        best = max(best,2*(x1*(1-x1)+c1*d1)**.5)
    assert -1e-12<=answer["cross_block_norm"][1]-best<.001

# True entry intervals may have different widths. With M12=.8 and
# M21=b, feasibility is hypot(.4+b/2,.5) <= .6+b/2, i.e. b>=.25.
box = [[.8,.8],[0,.8],[.5,.5],[.5,.5],[0,0],[0,0]]
def with_box(interval):
    return conversion([.8,.4,.5,.5,0,0],source="synthetic calibration",
                      entry_box=[box[0],interval,*box[2:]])
for interval,left,right in [([0,.8],0.,.275),([.3,.5],.15,1-(.55**2+.25)**.5)]:
    result = with_box(interval)
    low,high = result["cross_power_fraction"]
    a,b = result["feasible_fraction"]
    assert low<=left+1e-12 and high>=right-1e-12
    assert max(abs(a-left),abs(b-right),a-low,high-b)<1e-8
    print("Boxed conversion",interval,[low,high],[a,b])
assert with_box([0,.2])["status"]=="incompatible"

subprocess.run([sys.executable,"-I",str(script.with_name("mueller_holdout.py"))],check=True)

subprocess.run([sys.executable,"-I",str(script.with_name("strip_return.py"))],check=True)

subprocess.run([sys.executable,"-I",str(script.with_name("strip_diffraction.py"))],check=True)

subprocess.run([sys.executable,"-I",str(script.with_name("reflected_mueller.py"))],check=True)

subprocess.run([sys.executable,"-I",str(script.with_name("pulse_gate.py"))],check=True)

subprocess.run([sys.executable,"-I",str(script.parents[1]/"benchmarks"/"strip_y.py")],check=True)

subprocess.run([sys.executable,"-I",str(script.parents[1]/"benchmarks"/"strip_window.py")],check=True)

subprocess.run([sys.executable,"-I",str(script.with_name("res2_axes.py"))],check=True)

subprocess.run([sys.executable,"-I",str(script.with_name("res2_holdout.py"))],check=True)

subprocess.run([sys.executable,"-I",str(script.with_name("sphere_momentum.py"))],check=True)

subprocess.run([sys.executable,"-I",str(script.with_name("standing.py"))],check=True)
subprocess.run([sys.executable,"-I",str(script.with_name("alignment.py"))],check=True)
subprocess.run([sys.executable,"-I",str(script.with_name("transported_pump.py"))],check=True)
subprocess.run([sys.executable,"-I",str(script.with_name("partial_analyzer.py"))],check=True)

for check in ("complex_gain.py","film_loads.py","film_window.py"):
    subprocess.run([sys.executable,"-I",str(script.parents[1]/"tests"/check)],check=True)

# Selected Python-only utilities have independent JSON stdin contracts.
from os_photonics.utilities import guide as utility_guide
from importlib import import_module
offline = [sys.executable,"-I","-m","os_photonics"]
catalog = json.loads(subprocess.check_output(offline+["--python-guide"]))
assert catalog==utility_guide() and "count_limits" in catalog
for name,entry in catalog.items():
    info = utility_guide(name)
    assert info["markdown"].strip()
    request = info["example"]
    if name=="paired":
        assert json.loads(subprocess.check_output(offline+["--python-example",name]))==request
        assert json.loads(subprocess.check_output(offline+["--python-guide",name]))==info
    actual = subprocess.check_output([sys.executable,"-I","-m",entry["module"]],
                                     input=json.dumps(request),text=True)
    result = getattr(import_module(entry["module"]),entry["function"])(**request)
    assert json.loads(actual)==json.loads(json.dumps(result))
    print("Utility",name,result["status"])

# A real cross-worker partial job. A source change must reject the old job.
import tempfile
import shutil
from field_workers import check as check_workers
from os_photonics import field_resume

with tempfile.TemporaryDirectory() as work:
    root = Path(work)/"job"
    shutil.copytree(Path(__file__).with_name("field_worker_fixture"),root)
    try:
        field_resume.resume(root,shard=[4,5])
    except ValueError as exc:
        if str(exc)!="use the original solver sources":
            raise
        print("worker fixture rejected after solver change")
    else:
        assert check_workers(root)

# Report cross-worker field differences separately from source identity.
from field_audit import audit as audit_vector
audit_vector(Path(__file__).with_name("field_vector32.zip"))
