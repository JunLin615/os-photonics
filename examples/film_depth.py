"""Synthetic film depth bounds and an independent one-dimensional heat balance."""
import json

from os_photonics import session
from os_photonics.depth import depth_bounds
from os_physics import solve as physics
from oxide_refine import coating, FROZEN

# Synthetic homogeneous thermal surrogate. Optical layer zero faces +z.
width, k, sink = 100e-6, 1., 300.
area = width**2
incident = .001
scale = [.999,1.001]
case = dict(task="bandbound",method="taylor",quantity="A",angle_deg=50,polarization="p",
            stack=coating(FROZEN),range_nm=[531,533],scale_range=scale,
            max_intervals=64,tolerance=.0001)


def mapped(row, n):
    dz = row["height_m"]/n
    watts = [0.]*n
    for z,p in zip(row["z_m"],row["power_W"]):
        watts[min(n-1,int(z/dz))] += p
    grid = dict(frame="bench",origin_m=[0.,0.,0.],shape=[1,1,n],spacing_m=[width,width,dz],
                generation_W_m3=[w/(area*dz) for w in watts],k_W_mK=k,
                faces={"z-":{"temperature_K":sink}})
    response = physics(dict(kind="thermal",grid=grid))
    assert abs(sum(response["environment_W"])/row["total_W"]-1)<1e-7
    moment = sum(w*(i+.5)*dz for i,w in enumerate(watts))
    rise = response["temperature_K"][-1]-sink
    error = (moment-row["moment_W_m"])/(area*k)
    assert abs(rise-moment/(area*k))<1e-8
    assert abs(error)<=.500001*dz*row["total_W"]/(area*k)
    return dict(cells=n,rise_K=rise,bias_K=error)


with session() as run:
    def watts(q):
        return [incident*x for x in run(q)["result"]["mean_A"]]

    total = watts(case)
    spans = [(0,4),(4,16)]
    parts = [watts(dict(case,layer_span=s)) for s in spans]
    lengths = [sum(FROZEN[a:b])*.25e-9 for a,b in spans]
    bound = depth_bounds(lengths,parts,total,scale)
    coarse = depth_bounds([sum(lengths)],[total],total,scale)
    assert coarse["moment_W_m"][0] < bound["moment_W_m"][0]
    assert bound["moment_W_m"][1] < coarse["moment_W_m"][1]
    # Additional overlapping spans from the same specimen. They are
    # simultaneous inequalities on powers, never additional sources.
    segments = [(i,i+2) for i in range(0,16,2)]
    fine = [watts(dict(case,layer_span=s)) for s in segments]
    widths = [sum(FROZEN[a:b])*.25e-9 for a,b in segments]
    sums = [(0,2,parts[0]),(2,8,parts[1])]
    for a,b in [(1,5),(3,7),(0,6)]:
        sums.append((a,b,watts(dict(case,layer_span=[2*a,2*b]))))
    plain = depth_bounds(widths,fine,total,scale)
    joint = depth_bounds(widths,fine,total,scale,spans=sums)
    assert plain["moment_W_m"][0] <= joint["moment_W_m"][0]+1e-23
    assert plain["moment_W_m"][1] >= joint["moment_W_m"][1]-1e-23
    print(json.dumps({label:[m/(area*k) for m in row["moment_W_m"]]
                      for label,row in (("two_K",bound),("eight_K",plain),("joint_K",joint))}))
    for key in ("lower","upper"):
        loads = joint[key]["power_W"]
        for a,b,(low,high) in sums:
            assert low-1e-16 <= sum(loads[a:b]) <= high+1e-16
        mapped(joint[key],16)
        row = bound[key]
        print(json.dumps(dict(extreme=key,relaxed=row,rise_K=row["moment_W_m"]/(area*k),
                              mapping=[mapped(row,n) for n in (4,16)])))

# Both power constraints bind here. For total 3 and two layers of
# equal unit thickness the minimum puts two units at z=0, one at z=1.
assert depth_bounds([1,1],[[0,2],[0,2]],[3,3])["moment_W_m"] == [1,5]
try:
    depth_bounds([1],[[0,1]],[2,3])
except ValueError:
    pass
else:
    raise AssertionError("accepted incompatible segment powers")


# Independent enumeration for a small integer network.
from itertools import product
sums = [(0,2,[1,2]),(1,3,[3,4])]
trial = depth_bounds([1,1,1],[[0,3]]*3,[4,4],spans=sums)
moments = [2*a+b for a,b,c in product(range(4),repeat=3)
           if a+b+c==4 and 1<=a+b<=2 and 3<=b+c<=4]
assert trial["moment_W_m"] == [min(moments),max(moments)+4]
try:
    depth_bounds([1,1,1],[[0,3]]*3,[4,4],spans=[(0,2,[0,1]),(1,3,[0,1])])
except ValueError:
    pass
else:
    raise AssertionError("accepted incompatible overlaps")


# +z points from the heat sink to the illuminated surface. Plate bins
# arrive front first, so reverse the order for the thermal grid.
from math import exp
slab = dict(task="backside",wavelength_nm=600,polarization="s",substrate_n=1.5,
            incident_n=1.5,exit_n=1.5,coherence=.4,substrate_thickness_nm=1e6,
            alpha_power_m_inv=1000)
coated = {"task":"backside","wavelength_nm":532,"polarization":"p","angle_deg":45,"substrate_n":2.2,"substrate_thickness_nm":1000000,"coherence":0.4,"layers":[{"n":[2,0.03],"thickness_nm":80},{"n":1.45,"thickness_nm":93}],"layer_absorption":True,"back_layers":[{"n":[1.8,0.03],"thickness_nm":81},{"n":[2.3,0.1],"thickness_nm":49}],"alpha_power_m_inv":200}
power = 1e-6
with session() as run:
    for sample in (slab,coated):
        series = []
        for count in (4,8,16,32):
            result = run(dict(sample,depth_cells=count))["result"]
            bins = result["depth"]
            dz = bins["spacing_nm"]*1e-9
            watts = [power*v for v in reversed(bins["fractions"])]
            assert min(watts)>=0 and abs(sum(watts)-power*result["A"])<1e-18
            grid = dict(frame="bench",origin_m=[0.]*3,shape=[1,1,count],spacing_m=[width,width,dz],
                        generation_W_m3=[p/(area*dz) for p in watts],k_W_mK=k,
                        faces={"z-":{"temperature_K":sink}})
            answer = physics(dict(kind="thermal",grid=grid))
            assert abs(sum(answer["environment_W"])/sum(watts)-1)<1e-6
            moment = sum((i+.5)*dz*p for i,p in enumerate(watts))
            rise = answer["temperature_K"][-1]-sink
            assert abs(rise-moment/(area*k))<1e-8
            continuous = power*bins["moment_nm"]*1e-9/(area*k)
            midpoint = power*bins["midpoint_nm"]*1e-9/(area*k)
            assert abs(midpoint-rise) < 1e-8
            assert abs(midpoint-continuous) <= .500001*dz*sum(watts)/(area*k)
            series.append(dict(count=count,rise_K=rise,continuous_K=continuous,
                               mapping_error_K=midpoint-continuous,location_bound_K=.5*dz*sum(watts)/(area*k)))
        if sample is slab:
            # Integral of (d-x) alpha exp(-alpha x) from 0 to d, alpha*d=1.
            exact = power*1e-3*exp(-1)/(area*k)
            assert abs(continuous-exact)<1e-12
            errors = [abs(row["rise_K"]-exact) for row in series]
            assert all(3.9 < a/b < 4.1 for a,b in zip(errors,errors[1:]))
        print(json.dumps(dict(plate_power_W=sum(watts),plate_depth=series)))


# Exact interface values for piecewise constant thermal conductivity.
from os_photonics.depth import plate_interfaces
settings = dict(power_W=power,area_m2=area,k_W_mK=[k]*5,rear_K=sink,source="synthetic plate")
uniform = plate_interfaces(result,**settings)
assert abs(uniform["faces_K"][0][0]-sink-continuous)<1e-10
assert abs(uniform["rear_out_W"]-sum(watts))<1e-18
contact = 1e-4
joined = plate_interfaces(result,contacts_m2K_W=[0,contact,0,0],**settings)
jump = result["front_A"]*power*contact/area
assert abs(joined["faces_K"][1][1]-joined["faces_K"][2][0]-jump)<1e-11
assert abs(joined["faces_K"][0][0]-uniform["faces_K"][0][0]-jump)<1e-11
# Equal prescribed temperatures split the heat by the exact first moment.
fixed = plate_interfaces(result,front_K=sink,**settings)
assert abs(fixed["front_out_W"]-power*bins["moment_nm"]/bins["total_nm"])<1e-18
assert abs(fixed["front_residual_K"])<1e-10
properties = dict(settings,power_W=0,k_W_mK=[1,2,3,4,5])
dark = plate_interfaces(result,front_K=310,front_m2K_W=1e-5,rear_m2K_W=2e-5,
                        contacts_m2K_W=[contact]*4,**properties)
expected = 10*area/(3e-5+4*contact+sum(l["thickness_nm"]*1e-9/(i+1)
                                      for i,l in enumerate(bins["elements"])))
assert abs(dark["rear_out_W"]/expected-1)<1e-12 and dark["front_out_W"]<0
print(json.dumps(dict(interface_jump_K=jump,front_fixed_W=fixed["front_out_W"],
                      rear_fixed_W=fixed["rear_out_W"])))


# Equal baths with exponential loss give an interior maximum.
from math import log
from os_photonics.depth import plate_peak
x = -log(1-exp(-1))
reference_peak = sink+power*1e-3*(1-exp(-x)-(1-exp(-1))*x)/(area*k)
widths = []
with session() as run:
    for count in (4,16,64):
        resolved = run(dict(slab,depth_cells=count,depth_sections=True))["result"]
        peak = plate_peak(resolved,power_W=power,area_m2=area,k_W_mK=[k],rear_K=sink,
                          front_K=sink,source="synthetic equal baths")
        low, high = peak["peak_K"]
        widths.append(high-low)
        assert low <= reference_peak <= high
        assert any(row["range_nm"][0] <= x*1e6 <= row["range_nm"][1]
                   for row in peak["possible_sections"])
    assert widths[2]<widths[1]<widths[0]
    coated_depth = run(dict(coated,depth_cells=32,depth_sections=True))["result"]
    endpoint = plate_peak(coated_depth,**settings)["peak_K"]
    assert abs(endpoint[0]-endpoint[1])<1e-12
    assert abs(endpoint[0]-uniform["faces_K"][0][0])<1e-10
print(json.dumps(dict(peak_K=peak["peak_K"],exact_peak_K=reference_peak,
                      possible_sections=peak["possible_sections"],widths_K=widths)))


# A weak transparent normal probe with fixed endpoints. Only the
# propagation phase is modeled. Pump and probe materials are separate.
from os_photonics.depth import probe_phase
from math import pi
mean_rise = power*1e-3*(exp(-1)-(1-exp(-1))/2)/(area*k)
assert peak["mean_K"][0][0] < sink+mean_rise < peak["mean_K"][0][1]
probe = dict(wavelength_nm=633,reference_K=sink,ambient_n=1,source="synthetic probe")
def phase_for(slope):
    law = dict(n=1.5,dn_dK=slope,expansion_per_K=2e-5)
    return probe_phase(peak,layers=[law],**probe)["phase_rad"]
phase = phase_for(-2e-5)
analytic = -2*pi*10*mean_rise/633
assert phase[0]<analytic<phase[1]<0
assert phase_for(-1e-5)==[0.,0.]
assert -2*pi*10*(reference_peak-sink)/633 < phase[0]
print(json.dumps(dict(mean_rise_K=mean_rise,phase_rad=phase,analytic_rad=analytic)))

# The thermal receiver starts at the coating exit. The cold plane at
# 500 nm removes heat without reflecting the optical field in this model.
from os_photonics.substrate_depth import slab
from pathlib import Path
from math import expm1
sub_case = json.loads(Path(__file__).with_name("substrate_depth.json").read_text())
errors = []
for count in [4,8,16]:
    window = slab(sub_case,width_m=1e-4,depth_nm=500,cells=count,
                  heat_fraction=1.,conversion_source="synthetic complete local thermalization")
    loss = window["optical"]
    grid = window["grid"]
    thermal = physics(dict(kind="thermal",grid=dict(grid,k_W_mK=1.,
                           faces={"z+":{"temperature_K":300.}})))
    rise = thermal["temperature_K"][0]-300
    assert abs(sum(thermal["environment_W"])-window["mapped_heat_W"])<1e-10
    assert abs(window["mapped_heat_W"]+loss["tail_W"]-loss["substrate_W"])<1e-16
    alpha = loss["decay_per_nm"]*1e9
    exact = loss["substrate_W"]*(5e-7+expm1(-alpha*5e-7)/alpha)/1e-8
    midpoint = sum((5e-7-(i+.5)*5e-7/count)*p for i,p in enumerate(loss["bins_W"]))/1e-8
    assert abs(rise-midpoint)<1e-9
    errors.append(exact-rise)
assert abs(exact-.0115557818224)<1e-11 and 0<errors[-1]<8.1e-6
assert all(3.9<a/b<4.1 for a,b in zip(errors,errors[1:]))
print("Substrate thermal window",window["mapped_heat_W"],loss["tail_W"],exact,errors)

# Predict a grid from the known source distribution, then independently
# solve the two neighboring choices on either side of the budget.
from os_photonics.substrate_depth import plan
choice = plan(window,k_W_mK=1.,tolerance_K=1e-5)
assert choice["cells"]==15 and abs(choice["entrance_rise_K"]-exact)<1e-13
for n,key in [(14,"previous_bias_K"),(15,"bias_K")]:
    candidate = slab(sub_case,width_m=1e-4,depth_nm=500,cells=n,
                     heat_fraction=1.,conversion_source="synthetic complete local thermalization")
    field = physics(dict(kind="thermal",grid=dict(candidate["grid"],k_W_mK=1.,
                         faces={"z+":{"temperature_K":300.}})))
    observed = exact-(field["temperature_K"][0]-300)
    assert abs(observed-choice[key])<1e-10
    assert (observed<=1e-5)==(n==15)
assert plan(window,k_W_mK=1.,tolerance_K=1e-15)["status"]=="unresolved"
print("Window plan",choice)
