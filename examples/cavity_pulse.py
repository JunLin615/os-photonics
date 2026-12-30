"""Compare frozen-carrier cavity leakage during and after a pump pulse."""
import cmath
import json
import math
import subprocess
import sys

from os_photonics.cavity import simulate
from relay_phase import replay


def pulse(n,v):
    return dict(ticks=n,drive_sqrt_W_m=[v.real,v.imag])


def check():
    # Direct one-step field recurrence. Complex drive changes phase at tick 13.
    packet = dict(source="synthetic",power_T=[.36,.51],round_trip_s=1e-9,
                  detuning_rad=-.83,segments=[pulse(13,1j),pulse(22,.6-.8j),pulse(8,0)])
    observed = json.loads(subprocess.check_output(
        [sys.executable,"-m","os_photonics.cavity"],input=json.dumps(packet),text=True))
    state = 0j
    for step,row in zip(packet["segments"],observed["segments"]):
        back = through = 0.
        for _ in range(step["ticks"]):
            drive = complex(*step["drive_sqrt_W_m"])
            forward = .6*drive+.8*state
            back += abs(-.8*drive+.6*state)**2
            through += .51*abs(forward)**2
            state = .7*cmath.exp(-.83j)*forward
        assert abs(state-complex(*row["return_sqrt_W_m"])) < 1e-12
        assert math.isclose(back*1e-9,row["reflected_J_m"],rel_tol=1e-12)
        assert math.isclose(through*1e-9,row["transmitted_J_m"],rel_tol=1e-12)
    # Single tick has no interference. Its total transmission including
    # decay equals the uniform-phase average, independent of detuning.
    one = simulate(**dict(packet,segments=[pulse(1,1)]))
    t = one["segments"][0]["transmitted_J_m"]
    assert math.isclose(t/1e-9,.36*.51)
    assert math.isclose((t+one["decay"]["transmitted_J_m"])/1e-9,.36*.51/(1-.64*.49))
    matched = dict(packet,power_T=[.001,.001],detuning_rad=0.,segments=[pulse(10**9,1)])
    long = simulate(**matched)
    assert abs(long["segments"][0]["transmitted_J_m"]-1)<2e-6


if __name__=="__main__":
    check()
    with open(sys.argv[1],encoding="utf8") as stream:
        table = json.load(stream)
    for pol in ("s","p"):
        carrier = replay(table,pol)
        packet = dict(source="synthetic frozen 532 nm",power_T=carrier["power_T"],
                      round_trip_s=1e-9,detuning_rad=0.,segments=[pulse(1000,1)])
        run = simulate(**packet)
        assert math.isclose(run["steady_T"],carrier["peak"],rel_tol=1e-7)
        gated = run["segments"][0]["transmitted_J_m"]/run["incident_J_m"]
        late = run["decay"]["transmitted_J_m"]/run["incident_J_m"]
        assert carrier["single_pass"] < gated < gated+late < carrier["peak"]
        print(json.dumps(dict(polarization=pol,packet=packet,steady=run["steady_T"],
                              gated=gated,late=late,balance_J_m=run["balance_error_J_m"])))
