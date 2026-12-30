"""Search for transient gain with a decaying period multiplier."""
import numpy as np
from scipy.integrate import solve_ivp
from os_photonics.guided_cycle import example
from os_photonics.guided_transient import transient


def direct(result, hz):
    witness = result["witness"]
    start = witness["start_cycles"]
    span = (start, start+witness["duration_cycles"])

    def jac(t, _):
        return result["matrices"](t)[0]/hz

    shot = solve_ivp(lambda t, y: jac(t, y) @ y, span, witness["initial"], method="Radau",
                     jac=jac, rtol=1e-9, atol=1e-11)
    if shot.success:
        error = np.linalg.norm(shot.y[:, -1]-witness["final"])/result["peak"]
        print("direct", error, error <= .001)
    else:
        print("unresolved shot")


def compare(power, ratio, fraction, gain, check=False):
    data = example()
    hz = float(ratio*np.sqrt(1000)/4e-4)
    print("W ratio fraction multiplier", power, ratio, fraction, gain, flush=True)
    previous = None
    for n, degree in ((4, 12), (8, 20)):
        pair = []
        for m in (64, 128):
            row = transient(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                            incident_W=power, peak_W=power*fraction, frequency_Hz=hz, multiplier=gain,
                            film_degree=n, support_degree=3*n, degree=degree, order=16, phases=64,
                            steps=200, tolerance_K=1e-10, divisions=4, time_steps=m)
            if row["status"] != "computed":
                print(row["status"])
                return
            pair.append(np.array([row["peak"], row["radius"]]))
        a, b = pair
        witness = row["witness"]
        print(n, "peak radius", b, "start length", witness["start_cycles"], witness["duration_cycles"],
              "max log norm", max(row["log_norm_per_s"]))
        print("step", abs(a/b-1), abs(a/b-1) <= .001)
        if previous is not None:
            print("space", abs(previous/b-1), abs(previous/b-1) <= .01)
        previous = b
    if min(abs(b-1)) <= 1e-4:
        print("unresolved")
    else:
        print("transient in decay", b[0] > 1 > b[1])
    if check:
        direct(row, hz)


if __name__ == "__main__":
    for power in (.04, .2):
        for ratio in (.1, .5, 1.75):
            compare(power, ratio, .6, 1.)
    compare(.12, .3, .4, 1., True)
    compare(.04, .5, .6, 40.)
    compare(.2, .5, .6, 0.)
    for scale in (.8, .9, .95, .98, .99, .995):
        compare(.2, .5, .6, scale*6.77441611, scale == .95)
