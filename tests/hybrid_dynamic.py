"""Independent energy, dynamics, moving radiation and thermal checks."""
import json
import subprocess
import sys
import numpy as np
from scipy.integrate import solve_ivp
from os_photonics import hybrid_dynamic as dyn


def z(pairs):
    return np.asarray(pairs)@[1,1j]


def flux(a):
    return np.vdot(a,a).real


# Constant opposing force: rest at 1/2 s, then stick. Also test reversal symmetry.
for sign in (-1,1):
    mech = dict(mass_kg=2.,spring_N_m=0.,damping_Ns_m=0.,friction_limit_N=5.,
                force_N=sign,duration_s=1.)
    stopped = dyn.advance(x_m=0.,velocity_m_s=sign,**mech)
    assert stopped["arrest"] and stopped["duration_s"]==.5 and stopped["x_m"]==sign*.25
    assert stopped["friction_J"]==1.25 and stopped["balance_J"]==0.
    assert not dyn.advance(x_m=0.,velocity_m_s=0.,**mech)["dx_m"]

case = dyn.example()
cli = [sys.executable,"-BI","-m","os_photonics.hybrid_dynamic"]
result = json.loads(subprocess.check_output(cli,input=json.dumps(case).encode()))
assert result["status"]=="computed" and result["rejected"]
steps = result["steps"]
C = np.array(case["capacity_J_K"])
assert len(steps)==3 and steps[-1]["time_s"]==4e-9
for i,s in enumerate(steps):
    assert [v["native_counts"] for v in s["ports"]]==[[4,4],[2,2]]
    assert all(v["retained"]==4 for v in s["ports"])
    report = s["returned"]["report"]
    for row,port in zip(report["samples"],s["ports"]):
        high = row["frequency_Hz"]=="330000000000000"
        a = z(case["receiver"]["lines"][int(high)]["incident"])
        power = flux(z(row["S"])@a)
        extra = sum(flux(z(v["S"])@a) for v in row["other_guided"])
        assert (extra>0)==high
        power += extra
        for matrix in row["absorption"]+list(row["lead_absorption"].values()):
            power += np.vdot(a,z(matrix)@a).real
        for key,matrix in row["radiation"].items():
            if key!="gap2":
                power += np.vdot(a,z(matrix)@a).real
        waves = port["edge_waves"]["gap2"]
        out,back = (z(waves[key])@a for key in ("emitted","returned"))
        spec = case["edge_returns"][0]
        distance = np.asarray(spec["distance_nm"])+s["x_m"]*1e9*np.asarray(case["distance_slopes"][0])
        phase = np.exp(2j*np.pi*distance/row["wavelength_nm"])
        np.testing.assert_allclose(back,phase*(z(spec["matrix"])@(phase*out)),atol=1e-19)
        power += flux(out)-flux(back)
        assert abs(power-flux(a))<1e-12
    print(s["time_s"],s["x_m"],sum(s["mapping"]["covered_heat_W"]))
    if i==len(steps)-1:
        break
    h = s["duration_s"]
    m = s["motion"]
    F = sum(mu*sum(v["compression_N"] for v in stop["nodes"])
            for mu,stop in zip(case["carriage"]["friction"],report["local_stops"]))
    def rhs(t,y):
        x,v = y
        return v,(m["force_N"]-F-12*x-1e-8*v)/2e-16
    initial = [s["x_m"],s["velocity_m_s"]]
    ref = solve_ivp(rhs,[0,h],initial,atol=1e-18,rtol=1e-12).y[:,-1]
    print("midpoint minus independent integration",np.array([m["x_m"],m["velocity_m_s"]])-ref)
    assert abs(m["x_m"]-ref[0])<.1e-9 and abs(m["velocity_m_s"]-ref[1])<.02
    assert abs(m["balance_J"])<1e-28
    assert abs(m["friction_J"]-F*abs(m["dx_m"]))<1e-28
    heat = np.array(s["power_W"])
    assert abs(h*(heat.sum()-sum(s["mapping"]["covered_heat_W"]))+s["unmapped_friction_J"]-m["friction_J"])<1e-28
    def thermal(t,T):
        q = heat.copy()
        for a,b,g in s["network"]["links"]:
            q[a] += g*(T[b]-T[a])
            q[b] -= g*(T[b]-T[a])
        for a,g,u in s["network"]["convection"]:
            q[a] += g*(u-T[a])
        return q/C
    T = solve_ivp(thermal,[0,h],s["temperature_K"],atol=1e-11,rtol=1e-11).y[:,-1]
    shift = m["dx_m"]/240e-9
    old = T[12:32].reshape(-1,2).copy()
    assert abs(s["transport"]["unmapped_J"]-C[0]*shift*old[:,1].sum())<1e-24
    T[12:32:2] += shift*(300-old[:,0])
    T[13:32:2] += shift*(old[:,0]-old[:,1])
    np.testing.assert_allclose(T,steps[i+1]["temperature_K"],atol=1e-7,rtol=0)
    assert abs(s["transport"]["balance_J"])<1e-25

case["receiver"]["lines"][0]["frequency_Hz"] = "195e12"
missing = dyn.solve(**case)
assert missing["status"]=="incomplete" and not missing["steps"]
mapping = missing["attempt"]["mapping"]
assert mapping["uncovered_incident_W"]==9e-6 and sum(mapping["covered_heat_W"])>0
print("uncovered",mapping["uncovered_incident_W"])
