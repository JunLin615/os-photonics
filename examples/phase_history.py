"""Opposite mirror ramps, equal mean absorption, unequal final temperature."""
import json
from math import exp, fsum, pi
from os_photonics import solve
from os_photonics.opposed import sample, heat_history
from os_physics import solve as thermal

case = {"task":"linefocus","source":"synthetic","power_W":0.001,"length_y_m":0.000001,"center_m":[0,0,0],"device":{"wavelength_nm":532,"pitch_nm":30,"indices":[[[1.3,0.04]],[[1.2,0.01]]],"polarization":"TM","padding_cells":2,"pml_cells":5},"pupil":[{"range_deg":[-45,45],"amplitude":[1,0]}],"collection_deg":[-20,20],"opposed_pupil":[{"range_deg":[-45,45],"amplitude":[1,0]}]}
packet = sample(case)
a,b,d = [fsum(column) for column in zip(*packet["cells_W"])]
capacity,conductance,bath = 1e-6,3e-6,300.
relax = 1-exp(-conductance/capacity)
uniform = relax*a/conductance


def run(sign):
    # Exact exponential convolution of a + b cos(wt) + d sin(wt)
    # over one signed turn, independent of segmenting the load.
    omega = sign*2*pi
    exact = uniform+relax*((b-1j*d)/(conductance+1j*omega*capacity)).real
    results = []
    for n in (8,32):
        times = [i/n for i in range(n+1)]
        motion = dict(task="piston",wavelength_nm=532,interpolation="linear",
                      source="synthetic upstream mirror",frame="normal mirror at zero",
                      positive="away",clock="seconds",theta_rad=0.,rate_e_s=1.,
                      history_s_nm=[[0.,0.],[1.,sign*266.]])
        transfer = heat_history(packet,motion,times,[[0.,0.,0.]],
                                [0]*len(packet["cells_W"]),source="one thermal mass")
        load = transfer["extra_power_W"]
        assert max(map(abs,transfer["power_error_W"]))<1e-18
        assert abs(transfer["energy_J"]-a)<1e-15
        assert min(row[0] for row in load)>0
        # Preserve each interval's joules. The network sees no detector gate.
        net = dict(kind="thermal",integrator="exponential",times_s=times,
                   power_W=[0.],extra_power_W=load,capacity_J_K=[capacity],
                   initial_K=[bath],convection=[[0,conductance,bath]])
        out = thermal(net)
        deposited = fsum(row["input_J"] for row in out["intervals"])
        assert abs(deposited-a)<1e-15
        assert max(abs(r["imbalance_J"]) for r in out["intervals"])<1e-14
        rise = out["history_K"][-1][0]-bath
        results.append(dict(segments=n,energy_J=deposited,
                            peak_depth_change_W_m=max(abs(row[2]) for row in transfer["moment_change_W_m"]),rise_K=rise,error_K=rise-exact))
    assert abs(results[1]["error_K"])<abs(results[0]["error_K"])/10
    return dict(turn=sign,uniform_K=uniform,exact_K=exact,checks=results)


up,down = run(1),run(-1)
assert down["exact_K"]-up["exact_K"]>.08
print(json.dumps(dict(opposed_ramps=[up,down])))


def end_temperatures(sign, n, centered=False):
    # Rod endpoints at ±30 nm. Identical bath conductances and masses.
    # For linear nodal interpolation, an applied watt at z has load
    # difference 2*z/L. Layer-center assignment changes this functional.
    g,link,C = conductance/2,1e-6,capacity/2
    centers = [[0,0,-30e-9],[0,0,30e-9]]
    fractions = [((i//4+.5)/2 if centered else (i//2+.5)/4) for i in range(8)]
    weights = [[[0,1-v],[1,v]] for v in fractions]
    motion = dict(task="piston",wavelength_nm=532,interpolation="linear",
                  source="synthetic upstream mirror",frame="normal mirror at zero",
                  positive="away",clock="seconds",theta_rad=0.,rate_e_s=1.,
                  history_s_nm=[[0.,0.],[1.,sign*266.]])
    times = [j/n for j in range(n+1)]
    history = heat_history(packet,motion,times,centers,weights,source="two rod ends")
    depth = max(abs(row[2]) for row in history["moment_change_W_m"])
    assert (depth>1e-17)==centered
    assert abs(history["energy_J"]-a)<1e-15
    result = thermal(dict(kind="thermal",integrator="exponential",times_s=times,
        power_W=[0.,0.],extra_power_W=history["extra_power_W"],links=[[0,1,link]],
        capacity_J_K=[C,C],initial_K=[bath,bath],convection=[[0,g,bath],[1,g,bath]]))
    left,right = result["history_K"][-1]
    assert max(abs(r["imbalance_J"]) for r in result["intervals"])<1e-14
    # Compare with direct convolution of the signed first moment
    # of the original optical cells, independent of exported weights.
    alpha,beta,gamma = [fsum((2*(i//2+.5)/4-1)*v for i,v in enumerate(col))
                        for col in zip(*packet["cells_W"])]
    k = g+2*link
    exact = (1-exp(-k/C))*(alpha/k+((beta-1j*gamma)/(k+2j*pi*sign*C)).real)
    return dict(sign=sign,segments=n,centered=centered,depth_error_W_m=depth,
                mean_K=(left+right)/2-bath,difference_K=right-left,
                reference_K=exact,error_K=right-left-exact)


for direction,scalar in [(1,up),(-1,down)]:
    rough = end_temperatures(direction,8)
    fine = end_temperatures(direction,32)
    shifted = end_temperatures(direction,32,True)
    assert abs(fine["mean_K"]-scalar["checks"][-1]["rise_K"])<1e-9
    assert abs(fine["mean_K"]-shifted["mean_K"])<1e-9
    assert abs(fine["error_K"])<min(abs(rough["error_K"]),.0006)
    assert abs(fine["error_K"])<abs(shifted["error_K"])
    print(json.dumps(dict(rod=[rough,fine,shifted])))
