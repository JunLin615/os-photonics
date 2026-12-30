"""Period-map refinement, steady control and nonlinear held perturbation."""
import numpy as np
from scipy.integrate import solve_ivp
from os_photonics.guided_cycle import example
from os_photonics.guided_floquet import floquet
from os_photonics.guided_free_heat import free_heat, _mesh
from os_photonics.guided_time import _absorption


def perturb(row, spec):
    capacity, links = _mesh(spec["thermal"], spec["support_cells"])
    n = spec["thermal"]["count"]
    hz = spec["frequency_Hz"]
    lo, hi = spec["pump"]["valid_K"]

    def rhs(time, rise):
        temp = spec["bath_K"]+rise[:n]
        if min(temp) < lo or max(temp) > hi:
            raise ArithmeticError("outside range")
        light = spec["incident_W"]+spec["peak_W"]*np.cos(2*np.pi*hz*time)
        absorption = light*_absorption(spec["pump"], temp[None])[0]
        flux = -np.diff(np.r_[rise, 0.])/links
        heat = -np.diff(np.r_[0., flux])
        heat[:n] += absorption
        return heat/capacity

    if not np.isreal(row["leading"]) or not np.isreal(row["mode_K"]).all():
        print("unresolved real mode")
        return
    mode = row["mode_K"].real/max(abs(row["mode_K"]))
    target = row["leading"].real*mode
    for delta in (.001, .0005):
        shots = [solve_ivp(rhs, (0., 1/hz), row["initial_rise_K"]+s*delta*mode,
                           method="Radau", atol=1e-11, rtol=1e-10) for s in (1, -1)]
        if not all(r.success for r in shots):
            print("unresolved shot")
            continue
        diff = (shots[0].y[:, -1]-shots[1].y[:, -1])/(2*delta)
        relative = np.linalg.norm(np.sqrt(capacity)*(diff-target))/np.linalg.norm(np.sqrt(capacity)*target)
        print("perturb K", delta, relative, relative <= .001)


def compare(power, ratio, fraction, multiplier=1.):
    data = example()
    hz = float(ratio*np.sqrt(1000)/4e-4)
    previous = None
    print("W ratio fraction multiplier", power, ratio, fraction, multiplier)
    for n in (4, 8):
        base = dict(pump=data["pump"], thermal=dict(data["thermal"], count=n), support_cells=8*n,
                    incident_W=power, bath_K=data["bath_K"], multiplier=multiplier, tolerance_K=1e-10)
        spec = dict(base, frequency_Hz=hz, peak_W=fraction*power, phases=48, order=12, iterations=200)
        a, b = [floquet(**spec, steps=m) for m in (32, 64)]
        if not a["status"] == b["status"] == "computed":
            print(a["status"], b["status"])
            previous = None
            continue
        rate = b["rate_per_s"]
        print("n lead rate residual K eigen", n, b["leading"], rate, b["residual_K"], b["relative_residual"])
        if abs(rate) <= 1:
            print("unresolved sign")
            previous = None
            continue
        diff = abs(a["rate_per_s"]/rate-1)
        print("step", diff, diff <= .001, "growth" if rate > 0 else "decay")
        if previous is not None:
            grid = abs(previous/rate-1)
            print("grid", grid, grid <= .01)
        previous = rate
        if power == .12 and n == 4:
            perturb(b, spec)
        if n == 8:
            control = floquet(**dict(spec, peak_W=0.), steps=64)
            steady = free_heat(**base, steps=200)
            if control["status"] == steady["status"] == "computed":
                reference = steady["dominant_per_s"].real
                error = abs(control["rate_per_s"]/reference-1)
                print("steady", reference, "zero", error, error <= 1e-5, "driven shift", rate-reference)
            else:
                print(control["status"], steady["status"])


if __name__ == "__main__":
    for power in (.04, .2):
        for ratio in (.1, .5, 1.75):
            compare(power, ratio, .6)
        compare(power, .5, .6, 40.)
    compare(.12, .3, .4)
