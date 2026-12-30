"""Compare the fixed-center surrogate with power at an enclosed force zero."""
import json
import sys

from flint import arb, ctx
from os_photonics.force_curvature import bound, derivative
from os_photonics.radial_forecast import predict


def trial(data):
    radius = data["radius_nm"]
    center = arb(data["center"])
    step = arb("1e-9")
    omega = 2*arb.pi()*299792458000000000/532
    if not abs(center)+arb(".001") < arb(".005"):
        raise ValueError("outside analytic domain")
    (a, p), (b, q) = [list(map(arb, row)) for row in data["endpoints"]]
    floor = arb("1e-28")
    if not (a*b < 0 and abs(a) > floor and abs(b) > floor):
        raise ArithmeticError("weak or unbracketed crossing")
    cap = bound(radius_nm=radius, wavelength_nm=532, irradiance_W_m2=1000,
                mean_index=("1.5", ".01"), gradient_extent=".005", disk=".012", bits=256)
    # Net and axial momentum times c have the same analytic modulus bound.
    power = cap["analytic_force_N"]*299792458
    fine = derivative(nodes=list(map(arb, data["points"])), values=list(map(arb, data["powers_W"])),
                      half_width=arb(".001"), disk=arb(".012"), analytic_force_N=power,
                      method="shared")
    limits = (arb("3e-17"), arb("1e-32"))
    shifts = (arb("1e-18"), arb("1e-33"))
    for nodes in (3, 5, 9):
        result = predict(radius_nm=float(radius), wavelength_nm=532, mean_index=[1.5, .01],
                         spin=1, counter=[0, 1], irradiance_W_m2=1000, angles_deg=[90],
                         nodes=nodes, gradients=[float(center)])
        levels = [[arb(float(level["values"][i])) for i in (2, 1)]
                  for level in result["rows"][0]["levels"]]
        for label, curvature in (("disk", cap["curvature_N"]*299792458),
                                 ("shared", fine["curvature_N"])):
            # Chord over the unknown zero plus a uniform interpolation error.
            net = p.union(q)+arb(0, curvature*step**2/2)
            scores = []
            for i, target in enumerate((net, net/omega)):
                lo, hi = levels[0][i], levels[1][i]
                err = hi-target
                resolved = (2*target.rad() <= shifts[i] and abs(hi-lo) <= shifts[i]
                            and abs(target) > shifts[i] and abs(hi) > shifts[i])
                passed = resolved and hi*target > 0 and abs(err) <= limits[i] and 20*abs(err) <= abs(target)
                scores.append(dict(truth=target, predicted=hi, error=err, shift=hi-lo,
                                   resolved=resolved, passed=passed))
            yield dict(radius_nm=radius, center=data["center"], nodes=nodes, method=label,
                       curvature_W=curvature, net_W=scores[0], torque_Nm=scores[1])


if __name__ == "__main__":
    with ctx.workprec(256):
        for line in sys.stdin:
            for row in trial(json.loads(line)):
                print(json.dumps(row, default=str), flush=True)
