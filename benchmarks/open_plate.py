"""Two independent discretizations of a synthetic supported finite strip."""
from os_photonics import session

def case(n, pol, gap=0):
    row = [i for i in [1.3,[1.45,.02],1.3] for _ in range(n)]
    return dict(indices=[row]*n, pitch_nm=20/n, substrate_n=1.5, angle_deg=25,
                wavelength_nm=532, polarization=pol, gap_nm=gap)

with session() as run:
    spectrum = {}
    def lattice(n, pol, gap=0, pml=10, pad=5, **changes):
        q = dict(case(n,pol,gap),task="open2d",escape_panels=3,pml_cells=pml*n,padding_cells=pad*n)
        q.update(changes)
        result = run(q)["result"]
        assert result["status"] == "converged", result
        assert abs(result["background"]["balance_error"]) < 1e-12
        assert abs(result["flux_balance_error_nm"]) < 1e-7
        branch = result["escape"]
        assert branch["change_nm"] < 1e-8
        if not gap and pad == 5 and "indices" not in changes:
            spectrum[n,pml] = branch
        if changes.get("extra_fill"):
            print("Extra band",pol,20/n,result["iterations"],result["relative_residual"])
        return result["flux_scattering_nm"], result["absorption_nm"]

    def integral(n, pol, gap=0):
        q = dict(case(n,pol,gap),task="substrate2d")
        if pol == "TM":
            q["tm_cell"] = "square"
        ref = run(q)["result"]
        assert ref["status"] == "computed"
        if not gap:
            widths = spectrum[n,10]
            diff = max(abs(widths[key]-ref[key])
                       for key in ["upper_nm","ordinary_nm","supercritical_nm"])
            print("Branches",pol,20/n,widths,diff)
            if n == 2:
                assert diff < (.0002 if pol == "TE" else .0025)
        return ref["scattering_nm"], ref["absorption_nm"]

    for pol in ("TE","TM"):
        differences = []
        for n in [1,2]:
            fd,vi = lattice(n,pol),integral(n,pol)
            differences.append(max(abs(a-b) for a,b in zip(fd,vi)))
            print("Supported strip",pol,20/n,fd,vi)
        assert differences[1] < differences[0]
        assert differences[1] < (.0002 if pol=="TE" else .009)
        check = lattice(2,pol,extra_fill=True)
        assert max(abs(a-b) for a,b in zip(check,fd)) < 1e-7
        fine = lattice(4,pol,extra_fill=True)
        independent = integral(4,pol)
        print("Supported fine",pol,fine,independent)
        assert max(abs(a-b) for a,b in zip(fine,independent)) < .006
        wide = lattice(1,pol,pml=15)
        assert abs(spectrum[1,15]["minus_flux_nm"]) < .1*abs(spectrum[1,10]["minus_flux_nm"])
        padded = lattice(1,pol,pad=9)
        print("Boundary checks",pol,lattice(1,pol),wide,padded)
        bare = lattice(1,pol,indices=[[1,1,1]])
        assert bare == (0,0)
        # 30 nm air gap at 10 nm resolution. Reverse the angle on this
        # mirror-symmetric sample and check the scalar powers.
        plus = lattice(2,pol,30)
        minus = lattice(2,pol,30,angle_deg=-25)
        print("Separated strip",pol,plus,integral(2,pol,30))
        assert max(abs(a-b) for a,b in zip(plus,minus)) < 1e-6

        # Equal incident irradiance from the glass. Test complex bare fields
        # on both sides of the critical angle before adding the strip.
        from cmath import sqrt, exp
        from math import sin, cos, radians, pi
        for angle in (25,55):
            base = dict(case(1,pol,40), incidence_side="substrate",angle_deg=angle,
                        indices=[[1]])
            m = base["substrate_n"]
            q = m*sin(radians(angle))
            v = m*cos(radians(angle))
            w = sqrt(1-q*q)
            wave = exp(2j*pi/532*w*50)
            vi = run(dict(base,task="substrate2d"))["result"]
            if pol == "TE":
                expected = {"Ey":2*v*wave/(v+w)/sqrt(m)}
            else:
                H = 2*v*sqrt(m)*wave/(v+m*m*w)
                expected = {"Ex":-w*H, "Ez":-q*H}
            for name,value in expected.items():
                assert abs(complex(*vi[name][0][0])-value)<1e-11
            fd = run(dict(base,task="open2d"))["result"]
            assert abs(fd["background"]["balance_error"])<1e-12
            field = "Ey" if pol=="TE" else "Hy"
            if angle == 55:
                assert abs(abs(complex(*fd["background"]["r"]))-1)<1e-12
                deeper = run(dict(base,task="open2d",gap_nm=80))["result"]
                ratio = complex(*deeper[field][0][0])/complex(*fd[field][0][0])
                assert abs(ratio-exp(-2*fd["background"]["host_kz"][1]))<1e-12
                assert 0 < abs(ratio) < 1

        errors = []
        for n in (1,2):
            base = dict(case(n,pol), incidence_side="substrate",angle_deg=55)
            fd = run(dict(base,task="open2d",pml_cells=10*n,padding_cells=5*n,
                          escape_panels=3,extra_fill=True))["result"]
            if pol == "TM":
                base["tm_cell"] = "square"
            vi = run(dict(base,task="substrate2d"))["result"]
            assert fd["status"]=="converged" and vi["status"]=="computed"
            assert abs(fd["flux_balance_error_nm"])<1e-7
            widths = fd["escape"]["scattering_nm"],fd["absorption_nm"]
            target = vi["scattering_nm"],vi["absorption_nm"]
            errors.append(max(abs(a-b) for a,b in zip(widths,target)))
            print("TIR strip",pol,20/n,widths,target)
        assert errors[1]<errors[0] and errors[1] < (.003 if pol=="TE" else .019)

        # Finite angular glass illumination. Use one surviving absorbing
        # center sample and its mirror symmetry as a phase discriminator.
        device = dict(case(1,pol,30), incidence_side="substrate")
        del device["angle_deg"]
        if pol == "TM":
            device["tm_cell"] = "square"
        def focus(*bins):
            pupil = [dict(amplitude=[a,0],range_deg=[l,h]) for l,h,a in bins]
            reply = run(dict(task="subfocus",source="synthetic coherent pupil",
                             device=device,pupil=pupil,power_W=.001,length_y_m=1e-5))["result"]
            assert reply["status"]=="computed"
            assert abs(reply["diagnostics"]["optical_theorem"]) < 1e-10
            return reply

        ref = run(dict(device,task="substrate2d",angle_deg=55))["result"]
        narrow = focus((54.9995,55.0005,1))
        scale = radians(.001)*1.5/532
        for value,key in [(narrow["absorbed"],"absorption_nm"),
                          (narrow["lower"]["scattered"],"lower_nm"),
                          (narrow["upper"]["scattered"],"upper_nm")]:
            assert abs(value/scale-ref[key]) < 1e-8
        mixed = focus((30,58,1))
        assert 0 < mixed["upper"]["background"] < 1
        right = focus((44,58,1))
        assert right["upper"]["background"] == 0
        assert right["lower"]["interference"] < 0
        odd = focus((-58,-44,1),(44,58,-1))
        even = focus((-58,-44,1),(44,58,1))
        assert abs((odd["absorbed"]+even["absorbed"])/2-right["absorbed"]) < 1e-12
        if pol == "TE":
            assert odd["absorbed"] < 1e-25 < even["absorbed"]
        else:
            assert odd["absorbed"] > 2*even["absorbed"]
        print("Glass pupil",pol,odd["absorbed_W"],even["absorbed_W"],mixed["upper"])

        if pol=="TE":
            sequence = [odd["absorbed_W"]]
            for n in (2,3,4):
                device.update(case(n,pol,30))
                del device["angle_deg"]
                sequence.append(focus((-58,-44,1),(44,58,-1))["absorbed_W"])
            assert 1.9e-9 < sequence[1] < sequence[2] < sequence[3] < 2.5e-9
            print("Resolved dark center",sequence)

            for n in (2,4):
                settings = dict(source="synthetic line", power_W=.001,
                                pupil=[dict(range_deg=[-58,-44],amplitude=[1,0]),
                                       dict(range_deg=[44,58],amplitude=[-1,0])])
                data = case(n,pol,30)
                del data["angle_deg"]
                data.update(task="open2d",incidence_side="substrate",extra_fill=True,
                            pml_cells=8*n,padding_cells=4*n,escape_panels=3)
                independent = run(dict(data,glass_pupil=settings))["result"]
                actual = independent["beam"]["absorbed_W"]
                assert abs(actual/sequence[n-1]-1) < .006
                print("Lattice dark center",20/n,actual,sequence[n-1])

        data = case(2,pol,30)
        del data["angle_deg"]
        data.update(task="open2d",incidence_side="substrate",extra_fill=True,
                    pml_cells=16,padding_cells=8,escape_panels=3)
        def beam_ports(panels):
            beam = dict(source="synthetic mixed angles",power_W=.001,
                        pupil=[dict(range_deg=[30,58],amplitude=[1,0])],panels=panels)
            return run(dict(data,glass_pupil=beam))["result"]["beam"]["ports"]

        coarse,fine = beam_ports(3),beam_ports(6)
        assert abs(fine["optical_theorem_W"]) < 1e-14
        assert abs(fine["balance_W"]) < 1e-8
        for side in ("upper","lower"):
            assert abs(fine[side]["total_W"]-coarse[side]["total_W"])<1e-9
        print("Mixed lattice pupil",pol,fine)

# Export from installed Python, then replay without any field engine.
import json
from pathlib import Path
import subprocess
import sys
from os_photonics.glass_response import predict

spec = Path(__file__).resolve().parents[1]/"examples"/"glass_response.json"
cmd = [sys.executable,"-m","os_photonics.glass_response"]
operator = json.loads(subprocess.check_output(cmd+["build"],text=True,input=spec.read_text()))
held = operator["validation"]
assert max(map(abs,held["error_fraction"].values())) < 1e-9
x = [[.01,0],[0,.02],[0,0]]
y = [[0,0],[0,0],[.01,0]]
data = json.dumps(dict(model=operator,modes=[x,y]))
response = json.loads(subprocess.check_output(cmd+["predict"],text=True,input=data))
assert abs(response["incident_W"]-.0006)<1e-15
assert abs(response["residual_W"])<1e-12
# Relative phase reversal cancels the mutual terms in a two-mode average.
plus,minus = [predict(operator,[[*x[:2],[a,0]]]) for a in (.01,-.01)]
for name,v in response["outputs_W"].items():
    assert abs((plus["outputs_W"][name]+minus["outputs_W"][name])/2-v)<1e-15
print("Glass operator",held,response)
from copy import deepcopy
from os_photonics.glass_response import build, compare
from math import sqrt as real_sqrt
fine_spec = deepcopy(operator["input"])
grid = fine_spec["device"]
grid["pitch_nm"] /= 2
grid["indices"] = [[v for v in row for _ in range(2)]
                   for row in grid["indices"] for _ in range(2)]
refined = build(fine_spec)
bound = compare(operator,refined,"absorbed")
lo,hi = bound["absolute_interval"]
assert hi-lo < 1e-10 and lo > 1e-8
with session() as run:
    def direct(model):
        spec = model["input"]
        pupil = []
        for angle,z in zip(spec["ranges_deg"],bound["modes"][0]):
            scale = real_sqrt(radians(angle[1]-angle[0]))
            pupil.append(dict(range_deg=angle,amplitude=[v/scale for v in z]))
        request = dict(spec,task="subfocus",power_W=1.,pupil=pupil)
        del request["ranges_deg"]
        return run(request)["result"]["absorbed_W"]

    actual = direct(refined)-direct(operator)
    assert abs(actual-bound["signed_fraction"]) < 1e-9
print("Worst absorption shift",bound,actual)
# Imaginary coupling with unchanged diagonal, known eigenvalues ±0.2.
toy = deepcopy(operator)
for key,matrix in toy["matrices"].items():
    level = .5 if key in ("upper","absorbed") else 0.
    toy["matrices"][key] = [[[level if i==j else 0,0] for j in range(3)] for i in range(3)]
other = deepcopy(toy)
for key,sign in [("upper",1),("absorbed",-1)]:
    H = other["matrices"][key]
    H[0][1][1],H[1][0][1] = sign*.2,-sign*.2
assert abs(abs(compare(toy,other,"upper")["signed_fraction"])-.2)<1e-11
other["input"]["focus_nm"][0] += 1
try:
    compare(toy,other,"upper")
except ValueError:
    pass
else:
    raise AssertionError("changed reference focus")
# Synthetic two-bin partial coherence. Independent realization as two
# incoherent rank-one drives, all square amplitudes in watts.
from os_photonics.glass_response import constrain
from math import sqrt as real_sqrt

def mixture(x,y):
    s = real_sqrt(.0005)
    return [[[s,0],[0,0],[s*x,s*y]],
            [[0,0],[0,0],[s*real_sqrt(max(0,1-x*x-y*y)),0]]]

observed = predict(operator,mixture(.6,.3))["outputs_W"]
assert abs(observed["absorbed"]*1e9-102.424588)<1e-4
request = dict(source="synthetic dark bins",powers_W=[.0005,0,.0005],readings=[])
ranges = []
for channel in (None,"glass_2","glass_3"):
    if channel:
        z = observed[channel]
        request["readings"].append(dict(channel=channel,saturated=False,
                                        range_W=[z-2e-10,z+2e-10]))
    bound = constrain(operator,request)["channels"]["absorbed"]
    ranges.append(bound["range_W"])
    for limit,pair in zip(bound["range_W"],bound["gamma_at_limits"]):
        test = predict(operator,mixture(*pair))["outputs_W"]
        assert abs(test["absorbed"]-limit)<1e-15
        for reading in request["readings"]:
            assert abs(test[reading["channel"]]-observed[reading["channel"]])<=2.00001e-10
assert ranges[0][1] > ranges[1][1] > 110e-9 > ranges[2][1]
assert ranges[2][0] > 101e-9 and ranges[2][1] < 104e-9
print("Two-mode bounds",ranges)
request["readouts"] = dict(radiated={k:1 for k in observed if k!="absorbed"},
                           difference={"glass_2":1,"glass_3":-1})
coarse = constrain(operator,request)["channels"]
fine = constrain(refined,request)["channels"]
for channel in request["readouts"]["radiated"]:
    a,b = coarse[channel]["range_W"]
    x,y = fine[channel]["range_W"]
    assert max(a,x) <= min(b,y)
assert coarse["absorbed"]["range_W"][1] < 104e-9 < fine["absorbed"]["range_W"][0]
assert fine["absorbed"]["range_W"][1] < 110e-9
assert coarse["radiated"]["range_W"][0] - fine["radiated"]["range_W"][1] > .8e-9
assert coarse["difference"]["range_W"][1] < 0
print("Shared dark readings",coarse["absorbed"],fine["absorbed"])
# One prospective full-collection reading on the coarse synthetic input.
# Its stated error applies to the sum, not to each detector separately.
extra = deepcopy(request)
z = sum(observed[k] for k in request["readouts"]["radiated"])
extra["readings"].append(dict(channel="radiated",saturated=False,range_W=[z-2e-10,z+2e-10]))
assert constrain(operator,extra)["status"]=="bounded"
assert constrain(refined,extra)["status"]!="bounded"
request["readings"][0]["saturated"] = True
assert constrain(operator,request)["status"] == "unresolved"
from os_photonics.glass_response import count, _poisson

def photo(seconds,qe,reference=None):
    frames = [dict(channel=key,seconds=seconds,dark_mean_e=[4,6],saturated=False,
                   electrons=round(5+observed[key]*seconds*.5*532e-9/(6.62607015e-34*299792458)))
              for key in ("glass_2","glass_3")]
    data = dict(source="rounded synthetic means",stationary=True,noise="poisson",
                powers_W=[.0005,0,.0005],alpha=.05,shared_qe=qe,frames=frames)
    if reference is not None:
        data["reference"] = reference
    box = count(operator,data)
    if reference is not None:
        assert box["reference_qe"][0] < .5 < box["reference_qe"][1]
        assert count(operator,dict(data,reference=dict(reference,saturated=True)))["status"]=="unresolved"
        assert count(operator,dict(data,reference=dict(reference,electrons=100)))["status"]=="incompatible"
    for gamma in box["channels"]["absorbed"]["gamma_at_limits"]:
        outputs = predict(operator,mixture(*gamma))["outputs_W"]
        l,h = box["shared_qe"]
        for key,(a,b) in box["qe_weighted_W"].items():
            l,h = max(l,a/outputs[key]),min(h,b/outputs[key])
        assert l<=h+1e-9
    frames[0]["saturated"]=True
    assert count(operator,data)["status"]=="unresolved"
    return box["channels"]["absorbed"]["range_W"]

short = photo(1e-7,[.5,.5])
long = photo(1e-5,[.5,.5])
unknown = photo(1e-5,[.45,.55])
assert _poisson(0,5)==[0,5]
assert long[1] < short[1] < 110e-9 < unknown[1]
assert all(a<=observed["absorbed"]<=b for a,b in [short,long,unknown])
print("Poisson and calibration",short,long,unknown)
lamp = dict(source="synthetic transfer standard",power_W=[29.9e-9,30.1e-9],
            wavelength_nm=532,electrons=401728,dark_mean_e=[4,6],seconds=1e-5,
            max_qe_change=.001,saturated=False)
calibrated = photo(1e-5,[.45,.55],lamp)
drifted = photo(1e-5,[.45,.55],dict(lamp,max_qe_change=.06))
assert calibrated[0] < observed["absorbed"] < calibrated[1] < 105e-9 < 110e-9 < drifted[1]
print("Reference exposure",calibrated,drifted)

# Tiny constant channel fractions cannot hide incompatible efficiency ranges.
dark = deepcopy(toy)
for key,matrix in dark["matrices"].items():
    level = 5e-14 if key in ("upper","glass_0") else 1-1e-13 if key=="glass_1" else 0.
    dark["matrices"][key] = [[[level if i==j else 0,0] for j in range(3)] for i in range(3)]
frames = [dict(channel=k,electrons=n,seconds=1,dark_mean_e=[0,0],saturated=False)
          for k,n in [("upper",25),("glass_0",100)]]
dark_counts = dict(source="synthetic tiny channels",stationary=True,noise="poisson",
                   powers_W=[.0005,0,.0005],alpha=.05,shared_qe=[.1,1],frames=frames)
assert count(dark,dark_counts)["status"] != "bounded"
frames[1]["electrons"] = 25
assert count(dark,dark_counts)["status"] == "bounded"
# A bare glass interface cannot populate an unilluminated window.
blank = deepcopy(operator["input"])
blank["device"]["indices"] = [[1]]
blank["ranges_deg"] = [[-58,-44],[44,58]]
empty = build(blank)
zero = dict(source="synthetic null",noise="poisson",stationary=True,alpha=.05,
            powers_W=[.0005,.0005],shared_qe=[.5,.5],frames=[
                dict(channel="glass_2",electrons=100,seconds=1,dark_mean_e=[0,0],saturated=False)])
assert count(empty,zero)["status"] != "bounded"
zero["frames"][0]["electrons"] = 0
assert count(empty,zero)["status"] == "bounded"

# Rounded counts include power leakage from the two bright adjacent windows.
data = dict(source="synthetic spill",noise="poisson",stationary=True,alpha=.05,
            powers_W=[.0005,0,.0005],shared_qe=[.5,.5],frames=[])
for k,j in [("glass_2","glass_1"),("glass_3","glass_4")]:
    electrons = round(5+(observed[k]+1e-5*observed[j])*.5*1e-5*532e-9/(6.62607015e-34*299792458))
    data["frames"].append(dict(channel=k,electrons=electrons,seconds=1e-5,
                               dark_mean_e=[4,6],saturated=False))
wrong = count(operator,data)["channels"]["absorbed"]["range_W"]
data["pickup_source"] = "synthetic incoherent spill matrix"
for frame,key in zip(data["frames"],["glass_1","glass_4"]):
    frame["pickup"] = {frame["channel"]:1,key:1e-5}
correct = count(operator,data)["channels"]["absorbed"]["range_W"]
assert correct[0] < observed["absorbed"] < correct[1] < 110e-9 < wrong[0]
print("Angular spill",wrong,correct)
def spill_span(radius):
    test = deepcopy(data)
    for f,k in zip(test["frames"],["glass_1","glass_4"]):
        f["pickup"][k] = [1e-5-radius,1e-5+radius]
    bounds = count(operator,test)
    absorbed = bounds["channels"]["absorbed"]
    for gamma,qe in zip(absorbed["gamma_at_limits"],absorbed["qe_at_limits"]):
        out = predict(operator,mixture(*gamma))["outputs_W"]
        for f,k in zip(test["frames"],["glass_1","glass_4"]):
            key = f["channel"]
            l,h = bounds["qe_weighted_W"][key]
            assert qe*(out[key]+(1e-5-radius)*out[k]) <= h+1e-16
            assert qe*(out[key]+(1e-5+radius)*out[k]) >= l-1e-16
    return absorbed["range_W"]

tight = spill_span(2e-6)
broad = spill_span(5e-6)
assert broad[0] < tight[0] < correct[0] < correct[1] < tight[1] < 110e-9 < broad[1]
assert abs(tight[1]*1e9-106.57458)<.001 and abs(broad[1]*1e9-112.0664)<.001
print("Spill intervals",tight,broad)
data["frames"][1]["pickup"]["glass_2"] = .01
try:
    count(operator,data)
except ValueError:
    pass
else:
    raise AssertionError("duplicated optical power")
operator["matrices"]["upper"][0][0][0] = -1
try:
    predict(operator,[x])
except ValueError:
    pass
else:
    raise AssertionError("negative detector operator")

# A near-critical bare interface has no propagating host power in the continuum.
from math import asin, degrees
with session() as run:
    for pol in ("TE","TM"):
        pupil = dict(source="synthetic near critical",power_W=.001,panels=3,
                     pupil=[dict(range_deg=[41.85,41.90],amplitude=[1,0])])
        def edge(h,mode):
            data = dict(task="open2d",pitch_nm=h,indices=[[1]],wavelength_nm=532,
                        incidence_side="substrate",substrate_n=1.5,polarization=pol,
                        incidence_coordinate=mode,glass_pupil=pupil,escape_panels=2)
            return run(data)["result"]
        coarse,refined,aligned = edge(20,"phase"),edge(10,"phase"),edge(20,"gradient")
        assert abs(aligned["background"]["critical_deg"]-degrees(asin(1/1.5)))<1e-12
        assert abs(coarse["background"]["light_line_mismatch"]-1)<1e-12
        for item in (refined,aligned):
            assert item["background"]["light_line_mismatch"] == 0
            assert abs(item["beam"]["ports"]["upper"]["total_W"])<1e-15
        leak = coarse["beam"]["ports"]["upper"]["total_W"]
        assert leak>.00014
        print("Critical grid",pol,leak,coarse["background"])

# Match the detector angles across two different exterior formulations.
with session() as run:
    pupil = dict(source="synthetic finite windows",power_W=.001,focus_nm=[20,-40],
                 pupil=[dict(range_deg=[30,58],amplitude=[1,0])],panels=3,
                 glass_edges_deg=[-90,-58,-44,0,44,58,90])
    for pol in ("TE","TM"):
        prev = [float("inf")]*3
        for n in (1,2):
            dev = dict(case(n,pol,20),incidence_side="substrate")
            del dev["angle_deg"]
            if pol=="TM":
                dev["tm_cell"]="square"
            ref = run(dict(pupil,task="subfocus",length_y_m=1e-5,
                           device=dict(dev,task="substrate2d")))["result"]
            fd = run(dict(dev,task="open2d",glass_pupil=pupil,incidence_coordinate="gradient",
                          escape_panels=3,padding_cells=4*n,pml_cells=8*n,extra_fill=True))["result"]
            assert fd["status"]=="converged" and ref["status"]=="computed"
            assert abs(fd["beam"]["glass_minus_lower_W"])<1e-14
            def readings(out):
                dark,bright = out["glass_bins"][1],out["glass_bins"][4]
                assert dark["interference_W"]==dark["background_W"]==0
                assert abs(bright["background_W"]-.0005)<1e-15
                assert bright["interference_W"]<-3e-6
                return dark["total_W"],bright["interference_W"],bright["scattered_W"]
            x,y = readings(ref),readings(fd["beam"])
            diff = [abs(a-b) for a,b in zip(x,y)]
            assert all(d<p for d,p in zip(diff,prev))
            prev = diff
            print("Glass detector W",pol,20/n,x,y)
        assert all(d<p for d,p in zip(diff,[.4e-9,84e-9,3e-9]))

# Forward sum of bond currents, independent of inverse edge mapping.
from math import atan2, cos, sin, pi, radians, acos
with session() as run:
    for mode in ("phase","gradient"):
        last = -1
        for h in (20,10,5):
            pupil = dict(source="synthetic narrow TIR",power_W=.001,
                         pupil=[dict(range_deg=[59.9,60.1],amplitude=[1,0])],
                         glass_edges_deg=[-90,-60,60,90],receiver_coordinate="flux")
            data = dict(task="open2d",pitch_nm=h,indices=[[1]],wavelength_nm=532,
                        incidence_side="substrate",substrate_n=1.5,polarization="TM",
                        incidence_coordinate=mode,glass_pupil=pupil,escape_panels=2)
            beam = run(data)["result"]["beam"]
            p = beam["glass_bins"][2]["total_W"]
            accepted = 0
            kh = 2*pi*1.5*h/532
            for i in range(4000):
                xi = kh*sin(radians(59.9+.2*(i+.5)/4000))
                if mode=="gradient":
                    xi = 2*asin(xi/2)
                zeta = acos(2-cos(xi)-kh**2/2)
                accepted += atan2(sin(xi),sin(zeta)) > pi/3
            assert abs(p-.001*accepted/4000)<.13e-6
            assert last<=p<.0005 and abs(beam["glass_minus_lower_W"])<1e-15
            last = p
            print("Flux angle W",mode,h,p,accepted)

# Registration uncertainty couples both detector windows to one translation.
grid = [i*.00005 for i in range(-4,5)]
edges = sorted({-90.,90.,*(v+d for v in (-65.,-51.,-44.,0.,44.) for d in grid)})
cfg = json.loads(spec.read_text())
dense = build(dict(cfg,glass_edges_deg=edges))
windows = [dict(range_deg=span,saturated=False,
                range_W=[observed[key]-2e-10,observed[key]+2e-10])
           for span,key in [([-44,0],"glass_2"),([0,44],"glass_3")]]
alignment = dict(source="synthetic common rotation",powers_W=[.0005,0,.0005],
                 offsets_deg=grid,windows=windows)
from os_photonics.glass_response import register
outer = register(dense,dict(alignment,offsets_deg=[grid[0],0,grid[-1]]))
report = json.loads(subprocess.check_output(cmd+["register"],text=True,
                    input=json.dumps(dict(model=dense,request=alignment))))
assert report["status"]=="bracketed"
lo,hi = report["outer_W"]
assert outer["outer_W"][0]<=lo+1e-16 and hi<=outer["outer_W"][1]+1e-16
assert lo<observed["absorbed"]<hi
assert any(w["offset_deg"]==0 for w in report["witnesses"])
for w in report["witnesses"]:
    for p,pair in zip(w["range_W"],w["gamma_at_limits"]):
        out = predict(dense,mixture(*pair))["outputs_W"]
        assert lo-1e-16<=p<=hi+1e-16 and abs(p-out["absorbed"])<1e-15
        for item in windows:
            left,right = [edges.index(x+w["offset_deg"]) for x in item["range_deg"]]
            signal = sum(out[f"glass_{r}"] for r in range(left,right))
            a,b = item["range_W"]
            assert a-1e-15<=signal<=b+1e-15
print("Shared registration",outer["outer_W"],report["outer_W"],
      [(x["offset_deg"],x["range_W"]) for x in report["witnesses"]])

# A third, nonoverlapping aperture truncates a bright reflected band.
assert abs(lo*1e9-88.615394)<.001 and abs(hi*1e9-103.157101)<.001
assert min(w["range_W"][0] for w in report["witnesses"])<90e-9
def additional(error):
    center = 249672.003166e-9
    extra = dict(range_deg=[-65,-51],saturated=False,range_W=[center-error,center+error])
    result = register(dense,dict(alignment,windows=windows+[extra]))
    assert result["status"]=="bracketed"
    for node in result["witnesses"]:
        for gamma in node["gamma_at_limits"]:
            values = predict(dense,mixture(*gamma))["outputs_W"]
            for item in windows+[extra]:
                i,j = [edges.index(t+node["offset_deg"]) for t in item["range_deg"]]
                watt = sum(values[f"glass_{k}"] for k in range(i,j))
                a,b = item["range_W"]
                assert a-1e-15<=watt<=b+1e-15
    return result

accurate,loose = additional(10e-9),additional(50e-9)
assert accurate["outer_W"][0]>100e-9
assert min(w["range_W"][0] for w in loose["witnesses"])<99e-9
for item in (accurate,loose):
    a,b = item["outer_W"]
    assert lo<=a<observed["absorbed"]<b<=hi+1e-15
print("Third aperture W",accurate["outer_W"],loose["outer_W"])

assert len(accurate["excluded"])==6
for item in accurate["excluded"]:
    proof = item["certificate"]
    weights = proof["weights"]
    assert min(weights)>=0 and abs(sum(weights)-1)<1e-14
    x,y,t = [sum(w*v for w,v in zip(weights,col)) for col in zip(*proof["planes"])]
    assert t < -(x*x+y*y)**.5-.01

# Replace the bright reference by a known quarter-wave step on the second bin.
stepped = predict(dense,mixture(-.3,.6))["outputs_W"]
second = []
for item in windows:
    i,j = map(edges.index,item["range_deg"])
    value = sum(stepped[f"glass_{k}"] for k in range(i,j))
    second.append(dict(item,phase_rad=pi/2,range_W=[value-2e-10,value+2e-10]))
probe = register(dense,dict(alignment,windows=windows+second))
assert probe["status"]=="bracketed"
assert 101.69e-9<probe["outer_W"][0]<observed["absorbed"]<probe["outer_W"][1]<103.16e-9
for node in probe["witnesses"]:
    for x,y in node["gamma_at_limits"]:
        reading = predict(dense,mixture(-y,x))["outputs_W"]
        for item in second:
            i,j = [edges.index(z+node["offset_deg"]) for z in item["range_deg"]]
            value = sum(reading[f"glass_{k}"] for k in range(i,j))
            a,b = item["range_W"]
            assert a-1e-15<=value<=b+1e-15
wrong = register(dense,dict(alignment,windows=windows+[dict(w,phase_rad=-pi/2) for w in second]))
assert wrong["status"]=="incompatible"
print("Phase step",second,probe["outer_W"],wrong["status"])

def calibration(errors):
    reply = register(dense,dict(alignment,windows=windows+second,step_errors_rad=errors))
    assert reply["status"]=="bracketed"
    for w in reply["witnesses"]:
        angle = pi/2+w["step_error_rad"]
        for x,y in w["gamma_at_limits"]:
            drive = mixture(x*cos(angle)-y*sin(angle),y*cos(angle)+x*sin(angle))
            read = predict(dense,drive)["outputs_W"]
            for item in second:
                left,right = [edges.index(t+w["offset_deg"]) for t in item["range_deg"]]
                v = sum(read[f"glass_{k}"] for k in range(left,right))
                a,b = item["range_W"]
                assert a-1e-15<=v<=b+1e-15
    return reply["outer_W"]

for endpoint in (-.1,.1):
    fixed = register(dense,dict(alignment,windows=windows+second,step_errors_rad=[endpoint]))
    assert not fixed["witnesses"] and fixed["status"]!="bracketed"
wide = calibration([-.1,.1])
split = calibration([i*.025 for i in range(-4,5)])
assert wide[0]<98e-9<99e-9<split[0]<probe["outer_W"][0]
assert abs(split[0]*1e9-99.06734)<.001
print("Phase calibration W",wide,split)
