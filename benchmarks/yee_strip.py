"""Independent time-domain and Fourier-domain strip comparison."""
import json
from os_photonics import solve

case = solve(dict(task="examples"))["yee2d"]


def compare(a, b):
    ref = {order["m"]: order for order in b["orders"]}
    amp, power = [], []
    for order in a["orders"]:
        other = ref[order["m"]]
        for field in ("r", "t"):
            amp.append(abs(complex(*order[field])-complex(*other[field])))
        for field in ("R", "T"):
            power.append(abs(order[field]-other[field]))
    return dict(max_complex=max(amp), max_order_power=max(power),
                **{k: abs(a[k]-b[k]) for k in ("R", "T", "A")})


for pol, task in [("s", "grating"), ("p", "tm")]:
    request = dict(case, polarization=pol)
    short, long, moved, padded = [v["result"] for v in solve([
        dict(request, harmonic_check=True), dict(request, cycles=32), dict(request, shift_nm=160), dict(request, extra_pad=8)])]
    device = short["equivalent_device"]
    low, high = [v["result"] for v in solve([
        dict(device, task=task, harmonics=m, slices=80) for m in [5, 8]])]
    fine = short["fine"]
    pad_error = compare(fine, padded["fine"])
    assert max(pad_error.values()) < 1e-12
    assert fine["earliest_boundary_step"] > fine["steps"]
    assert [o["m"] for o in fine["orders"]] == [-1, 0, 1]
    # Translation through one quarter of the period changes the
    # complex phase and leaves the complete time trace power unchanged.
    for a, b in zip(fine["orders"], moved["fine"]["orders"]):
        for name in ("r", "t"):
            expected = complex(*a[name]) * (-1j)**a["m"]
            assert abs(complex(*b[name])-expected) < 1e-10
    assert abs(moved["fine"]["A"]-fine["A"]) < 1e-10
    error = compare(fine, high)
    assert error["max_complex"] < 0.013 and error["max_order_power"] < 0.008
    assert error["A"] < 0.001
    assert short["status"] == "unresolved" and "grid" in short["reasons"]
    if pol == "s":
        assert "fine_window" in short["reasons"]
    control = short["harmonic"]
    deltas = {key: control[key]["max_change"] for key in ("finite_window", "time_step", "space")}
    assert 0.014 < deltas["space"] < 0.018
    assert 0.001 < deltas["time_step"] < 0.002
    assert (0.009 < deltas["finite_window"] < 0.011 if pol == "s"
            else deltas["finite_window"] < 0.0003)
    for key in ("lattice", "continuous_time", "spatial_coarse"):
        assert abs(control[key]["discrete_balance_error"]) < 1e-11
    print(json.dumps(dict(polarization=pol, changes=deltas,
                          spatial_vs_fourier=compare(control["continuous_time"], high), absorption=fine["A"],
                          fourier_absorption=high["A"], cross_method=error, padding_change=pad_error,
                          fourier_change=compare(dict(high, orders=[o for o in high["orders"] if abs(o["m"]) <= 1]), low),
                          window_change=compare(fine, long["fine"]),
                          mesh_change=compare(fine, short["coarse"]),
                          residual=fine["discrete_balance_error"], reasons=short["reasons"])))
