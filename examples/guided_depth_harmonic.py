"""Continuous feedback, steady shooting derivative and fixed-index propagation."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_shoot import shoot
from os_photonics.guided_depth_harmonic import depth_harmonic

LIMITS = np.array([1e-7, 1e-9, 1e-9])


def constant(spec, hz, peak):
    """Cold Airy loss and independently propagated temperature and watts."""
    from scipy.linalg import expm

    pump, thermal = spec["pump"], spec["thermal"]
    n, rear = complex(*pump["n"]), pump["substrate_n"]
    phase = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    rho = (n-rear)/(n+rear)*np.exp(2j*phase*n)
    x, w = np.polynomial.legendre.leggauss(32)
    u = np.exp(1j*phase*n*(1+x)/2)
    e = 2*(u+rho/u)/(1+n+(1-n)*rho)
    watts = w/2*phase*(n*n).imag*abs(e)**2*peak
    cap, area = thermal["cap"], thermal["area_m2"]

    def generator(material, depth):
        return depth*np.array([[0., -1/(material["conductivity_W_mK"]*area)],
                               [-2j*np.pi*hz*material["capacity_J_m3K"]*area, 0.]])

    film = generator(cap, cap["thickness_m"])
    forced = sum(p*expm(film*(1-s)/2)[:, 1] for p, s in zip(watts, x))
    column = expm(film)[:, 0]
    bath = expm(generator(thermal, thermal["height_m"]))[0] @ np.array(
        [[1., -cap["contact_m2K_W"]/area], [0., 1.]])
    top = -(bath @ forced)/(bath @ column)
    return np.array([top, sum(watts), forced[1]+top*column[1]])


def derivative(spec, peak):
    delta = 1e-5
    rows = [shoot(**dict(spec, incident_W=spec["incident_W"]+sign*delta),
                  steps=512, residual_limit=1e-11) for sign in (1, -1)]
    if any(row["status"] != "computed" for row in rows):
        return None
    return np.array([rows[0][k]-rows[1][k] for k in ("top_K", "absorbed_W", "absorbed_W")])*peak/(2*delta)


def compare(power, ratio):
    data = example()
    spec = dict(thermal=data["thermal"], pump=data["pump"], incident_W=power, bath_K=data["bath_K"])
    peak = .01*power
    hz = float(ratio*np.sqrt(1000)/4e-4)

    def run(args, nodes=33, tolerance=1e-9, frozen=False):
        row = depth_harmonic(**args, nodes=nodes, tolerance=tolerance, max_nodes=2049,
                             frequency_Hz=hz, peak_W=peak, frozen=frozen)
        if row["status"] != "computed":
            print(row)
            return None
        return np.array([row["top_K"], row["absorbed_W"], row["support_W"]])

    fine = run(spec)
    cold = dict(spec, pump=dict(spec["pump"], dn_dK=0., dk_dK=0.))
    print("W Hz peak phasors K W W", power, hz, fine)
    checks = [("mesh", run(spec, 17, 1e-6), fine), ("fixed", run(cold), constant(cold, hz, peak)),
              ("frozen", run(spec, frozen=True), fine)]
    if hz == 0:
        checks.append(("derivative", derivative(spec, peak), fine))
    for label, value, reference in checks:
        if value is None or reference is None:
            print(label, "unresolved")
            continue
        delta = abs(value-reference)
        limit = LIMITS+(.01*abs(reference) if label == "frozen" else 0)
        print(label, delta, delta <= limit)


if __name__ == "__main__":
    for power in (.04, .2):
        for ratio in (0., .1, .5, 1.75):
            compare(power, ratio)
