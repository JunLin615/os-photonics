"""Synthetic, fixed-time optical energy ledger, per metre of invariant span."""
from math import exp, fsum, pi, sqrt
from os_photonics import solve


def pulse(refinement):
    # Same band, spectral energy density, time origin and three shutters.
    dw = .025/refinement
    windows = [[-40,0],[0,40],[-40,40]]
    frequencies = range(-40*refinement,40*refinement+1)
    input_bins = [[[1e-8*exp(-((j/refinement)**2)/72)/sqrt(refinement),0],[0,0]]
                  for j in frequencies]
    spacers = [dict(axis=[1,0,0],n_o=1,n_e=1,thickness_nm=d) for d in (800,1000)]
    load = dict(model="lorentz",source="synthetic",valid_nm=[400,1000],
                epsilon_inf=2,terms=[[.3,600,.2]])
    return dict(task="polarpulse",solver="oblique",
                      stack=dict(layers=spacers,substrate_n=load),
                      omega0_rad_fs=2*pi*299.792458/600,domega_rad_fs=dw,
                      amplitudes=input_bins,gates_fs=windows,layer_gates_fs=windows,
                      substrate_edges_nm=[0,50,150,300])


def ledger(refinement):
    q = pulse(refinement)
    windows = q["gates_fs"]
    data = solve(dict(q,substrate_gates_fs=windows))["result"]
    assert not data["warnings"]
    rows = []
    for i,gate in enumerate(data["substrate_depth"]["gates"]):
        assert gate["status"]=="integrated"
        net = data["incident"]["gates"][i]["energy_J_m"]-data["reflected"]["gates"][i]["energy_J_m"]
        stored = fsum(data["layer_gates"][i]["net_J_m"])
        change = gate["final_J_m"]-gate["initial_J_m"]
        loss = fsum(gate["slices_J_m"]+[gate["tail_J_m"]])
        assert abs(net-stored-change-loss)<1e-26
        rows.append([net,stored,change,loss])
    assert all(abs(a+b-c)<1e-26 for a,b,c in zip(*rows))
    return rows


if __name__=="__main__":
    coarse,fine = ledger(1),ledger(2)
    assert max(abs(a-b) for x,y in zip(coarse,fine) for a,b in zip(x,y))<1e-25
    assert fine[0][3]<5e-17<fine[0][0] and fine[1][1]<0
    print("gate_fs net_in_J_m spacer_change_J_m load_change_J_m damping_J_m")
    for gate,row in zip(["[-40,0]","[0,40]","[-40,40]"],fine):
        print(gate,*row)

    from os_photonics.damping_clock import bounds
    for dt in [.1,.2]:
        reading = bounds(pulse(1),windows_fs=[[-40,0]],offset_fs=[-dt,dt],
                         panels=2,clock_source="synthetic trigger bound")
        assert reading["status"]=="bounded"
        if dt==.1:
            assert reading["range_J_m"][1]<5e-17
        else:
            witnesses = [r["loss_J_m"] for r in reading["samples"]]
            assert min(witnesses)<5e-17<max(witnesses)
        print("Clock sensitivity",reading)
