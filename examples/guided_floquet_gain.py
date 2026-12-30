"""Artificial gain controls near the steady neutral rate."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_free_heat import free_heat
from os_photonics.guided_floquet import floquet


def steady(n, gain):
    data = example()
    spec = dict(pump=data["pump"], thermal=dict(data["thermal"], count=n), support_cells=8*n,
                incident_W=.2, bath_K=data["bath_K"], multiplier=gain, tolerance_K=1e-10)
    row = free_heat(**spec, steps=200)
    if row["status"] != "computed":
        raise ArithmeticError(row["status"])
    return spec, row["dominant_per_s"].real


def sign(rate):
    return "decay" if rate < -1 else "growth" if rate > 1 else "unresolved"


def direct(row, spec):
    """Finite-difference variational shot on the same truncated trajectory."""
    from scipy.integrate import solve_ivp
    from os_photonics.guided_time import _absorption
    from os_photonics.guided_free_heat import _mesh

    capacity, links = _mesh(spec["thermal"], spec["support_cells"])
    n = spec["thermal"]["count"]
    size = len(capacity)
    incidence = np.eye(size)-np.eye(size, k=1)
    conduction = -(incidence.T/links) @ incidence
    coeff = row["rise_fourier_K"][:, :n]
    offsets = .001*np.eye(n)
    hz = float(.5*np.sqrt(1000)/4e-4)
    lo, hi = spec["pump"]["valid_K"]

    def matrix(time, _):
        phase = 2*np.pi*hz*time
        temp = spec["bath_K"]+coeff[0].real+2*(np.exp(1j*phase*np.arange(1, len(coeff))) @ coeff[1:]).real
        if min(temp)-.001 < lo or max(temp)+.001 > hi:
            raise ArithmeticError("outside derivative range")
        plus, minus = np.split(_absorption(spec["pump"], temp+np.vstack((offsets, -offsets))), 2)
        jac = conduction.copy()
        power = spec["incident_W"]+.12*np.cos(phase)
        jac[:n, :n] += (plus-minus).T*(power*spec["multiplier"]/.002)
        return jac/capacity[:, None]

    if not np.isreal(row["leading"]) or not np.isreal(row["mode_K"]).all():
        print("unresolved real mode")
        return
    mode = row["mode_K"].real/max(abs(row["mode_K"]))
    shot = solve_ivp(lambda t, y: matrix(t, y) @ y, (0., 1/hz), mode, method="Radau",
                     jac=matrix, atol=1e-11, rtol=1e-10)
    if not shot.success:
        print("unresolved direct shot")
        return
    target = row["leading"].real*mode
    end = shot.y[:, -1]
    relative = np.linalg.norm(np.sqrt(capacity)*(end-target))/np.linalg.norm(np.sqrt(capacity)*target)
    projection = (capacity*mode) @ end/((capacity*mode) @ mode)
    rate = hz*np.log(abs(projection))
    error = abs(rate/row["rate_per_s"]-1)
    print("direct vector and rate", relative, relative <= .001, rate, error, error <= .001)


def compare(gain, steps):
    print("multiplier", gain)
    previous = None
    for n in (8, 16):
        spec, dc = steady(n, gain)
        rates = []
        for m in steps:
            row = floquet(**spec, phases=48, order=12, iterations=200, peak_W=.12, steps=m,
                          frequency_Hz=float(.5*np.sqrt(1000)/4e-4))
            if row["status"] != "computed":
                raise ArithmeticError(row["status"])
            rates.append(row["rate_per_s"])
        print(n, "steady", dc, sign(dc), "cyclic", rates, sign(rates[-1]))
        if abs(rates[-1]) > 1:
            if len(rates) > 1:
                diff = abs(rates[-2]/rates[-1]-1)
                print("step", diff, diff <= .001)
            if previous is not None:
                diff = abs(previous/rates[-1]-1)
                print("grid", diff, diff <= .01)
        if n == 8 and len(steps) > 1:
            direct(row, spec)
        previous = rates[-1]


if __name__ == "__main__":
    compare(40., [64])
    low, high = 1., 40.
    assert steady(8, low)[1] < 0 < steady(8, high)[1]
    for _ in range(32):
        mid = (low+high)/2
        if steady(8, mid)[1] < 0:
            low = mid
        else:
            high = mid
    print("steady neutral bracket", low, high)
    for scale in (.98, .99, .995):
        compare(scale*(low+high)/2, [64, 128])
