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
