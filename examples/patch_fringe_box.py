"""Shared influence uncertainty in a synthetic two-arm probe."""
from os_photonics.patch_fringe import patch_fringe_box
from patch_observable import rectangle, guided_model, guided_sensor


def check():
    # Constant sensitivity with an independent +/- 50% interval per
    # vertex. In the omitted sliver every coefficient is still positive.
    square = rectangle(0, 1)
    sensor = dict(square, source="synthetic", unit="m", heat_per_W=[1e-9]*4,
                  force_per_N=[[0]*3]*4,
                  absolute_error=dict(heat_per_W=[5e-10]*4, force_per_N=[[0]*3]*4))
    case = dict(source="constant", footprint=square, retained=rectangle(0, .99),
                flux_W_m2=[1]*4, traction_Pa=[[0]*3]*4, pump_gain=[1, 1],
                wavelength_nm=500, bias_turns=0)
    report = patch_fringe_box(**case, sensitivity=sensor)
    print(report["opd_intervals_m"], report["fringe"])
    assert report["fringe"]["shared_delta"][0] > 0
    assert report["fringe"]["independent_delta"][0] < 0
    # Sum of full and retained signed traction vanishes at one nodal
    # influence. Integrate (x-c)*(1-x-y) on x+y<=1, then add x<=1/2.
    # Full moments are 1/6,1/24 and retained moments 7/48,11/384.
    from fractions import Fraction
    c = float(Fraction(9, 40))
    tri = dict(frame="bench", nodes_m=[[0, 0, 0], [1, 0, 0], [0, 1, 0]], triangles=[[0, 1, 2]])
    signed = dict(tri, unit="m", source="one uncertain vertex", heat_per_W=[0]*3,
                  force_per_N=[[0]*3]*3, absolute_error=dict(heat_per_W=[0]*3,
                  force_per_N=[[0, 0, 1], [0]*3, [0]*3]))
    result = patch_fringe_box(**dict(case, footprint=tri, retained=rectangle(0, .5),
                                     flux_W_m2=[0]*3, sensitivity=signed,
                                     traction_Pa=[[0, 0, t] for t in (-c, 1-c, -c)]))
    assert result["opd_intervals_m"]["full"][1] > .004
    assert result["opd_intervals_m"]["sum"][1] < 1e-16
    partial = patch_fringe_box(**case, sensitivity=dict(sensor, **rectangle(0, .99)))
    assert partial["status"] == "unresolved" and partial["fringe"] is None
    assert partial["readout"]["retained"]["status"] == "computed"
    assert partial["readout"]["omitted"]["power_W"] > .009
    try:
        patch_fringe_box(**case, sensitivity=dict(sensor, unit="K"))
    except ValueError:
        pass
    else:
        raise AssertionError("non-OPD units accepted")


def guided():
    model, length, left, right = guided_model(None)
    sensor = guided_sensor(model, left, right)
    area = length**2
    case = dict(source="synthetic uniform pump", footprint=rectangle(0, 5*length/8, length),
                retained=rectangle(0, 9*length/16, length), flux_W_m2=[.25/area]*4,
                traction_Pa=[[0, 0, .75/(299792458*area)]]*4,
                wavelength_nm=633, pump_gain=[.9, 1.1], bias_turns=0)
    for error in (0, .05, .25, .75):
        limits = dict(heat_per_W=[error*abs(v) for v in sensor["heat_per_W"]],
                      force_per_N=[[error*abs(v) for v in row] for row in sensor["force_per_N"]])
        result = patch_fringe_box(**case, sensitivity=dict(sensor, absolute_error=limits))
        lo, hi = result["fringe"]["shared_delta"]
        print(error, result["opd_intervals_m"], [lo, hi])
        if error <= .25:
            assert hi < 0
        else:
            assert lo < 0 < hi
    # A sign reversal inside the 75% stress case. Move every influential
    # coefficient downwards. Nominal load densities are nonnegative.
    move = .74
    shifted = dict(sensor, heat_per_W=[v-move*abs(v) for v in sensor["heat_per_W"]],
                   force_per_N=[[v-move*abs(v) for v in row] for row in sensor["force_per_N"]])
    altered = patch_fringe_box(**case, sensitivity=shifted)
    print("Downward perturbation", altered["fringe"]["shared_delta"])
    assert altered["fringe"]["shared_delta"][0] > 0


if __name__ == "__main__":
    check()
    guided()
