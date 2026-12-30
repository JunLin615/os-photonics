"""Scaling checks and analytic endpoint exceptions."""
from flint import arb, ctx
from os_photonics.force_curvature import bound, bracket

with ctx.workprec(224):
    q = dict(radius_nm=142, wavelength_nm=532, irradiance_W_m2=1000,
             mean_index=("1.5", ".01"), gradient_extent=".004", disk=".012")
    cap = bound(**q)
    assert cap["status"] == "bounded" and cap["loss_floor"] > 0
    doubled = bound(**dict(q, radius_nm=284))
    assert abs(doubled["curvature_N"]/cap["curvature_N"]-8) < arb("1e-50")
    assert bound(**dict(q, disk=".02"))["status"] == "unresolved"
    params = dict(left_N=arb(-1), right_N=arb(1), half_width=arb(1),
                  curvature_N=arb(0), minimum_N=arb(".01"))
    assert bracket(**params)["unique"]
    # x³ has opposite endpoints but its derivative vanishes at the center.
    cubic = bracket(**dict(params, curvature_N=arb(6)))
    assert cubic["opposite"] and not cubic["monotone"] and not cubic["unique"]
    assert not bracket(**dict(params, minimum_N=arb(1)))["strong"]
    assert not bracket(**dict(params, right_N=arb(-2)))["unique"]

from os_photonics.force_curvature import cubic

with ctx.workprec(224):
    # f(x) = x + 2x² + 3x³ + x⁴ on the unit disk, bounded there by 7.
    def pair(t):
        return [x+2*x*x+3*x**3+x**4 for x in (-t, t)]

    h = arb(".01")
    result = cubic(outer=pair(h), inner=pair(h/2), half_width=h,
                   disk=arb(1), analytic_force_N=arb(7), minimum_N=arb(0))
    assert result["unique"] and result["center_slope_N"].contains(1)
    assert result["variation_N"].upper() >= 4*h+9*h*h+4*h**3
    # An odd cubic with two additional roots has a zero in each half.
    h = arb(".001")
    inner = h/2
    f = lambda x: x**3-h*h*x/4
    result = cubic(outer=[f(-h), f(h)], inner=[f(-inner), f(inner)], half_width=h,
                   disk=arb(1), analytic_force_N=arb(2), minimum_N=arb(0))
    assert not result["unique"] and not result["monotone"]

from os_photonics.force_curvature import derivative

with ctx.workprec(224):
    nodes = list(map(arb, ("-1", "-.5", "0", ".5", "1")))
    h = arb(".02")
    y = [1/(1-h*t) for t in nodes]
    params = dict(nodes=nodes, values=y, half_width=h, disk=arb(".5"), analytic_force_N=arb(2))
    result = derivative(**params)
    assert result["monotone"] and result["slope_N"].contains(1)
    assert result["variation_N"] >= 1/(1-h)**2-1
    assert not derivative(**dict(params, values=[(t*h)**2 for t in nodes]))["monotone"]
    try:
        derivative(**dict(params, nodes=nodes[:-1]+[nodes[0]]))
    except ValueError:
        pass
    else:
        raise AssertionError("repeated node accepted")

with ctx.workprec(224):
    for method in ("inverse", "shared"):
        result = derivative(**params, method=method)
        assert result["monotone"] and result["slope_N"].contains(1)
        assert result["variation_N"] >= 1/(1-h)**2-1
        for degree in (5, 6, 19, 20):
            # The extra power contributes no slope at the origin.
            data = [t*h+(t*h)**degree for t in nodes]
            result = derivative(**dict(params, values=data), method=method)
            assert result["slope_N"].contains(1)
            assert result["variation_N"] >= degree*h**(degree-1)
            assert result["curvature_N"] >= degree*(degree-1)*h**(degree-2)
    for method in ("direct", "inverse", "shared"):
        cap = derivative(**params, method=method)["curvature_N"]
        assert cap >= 2/(1-h)**3
