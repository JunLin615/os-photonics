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
