"""Synthetic flux checks against plane waves and direct spectral integration."""
import math
import random
from os_photonics import session

det = dict(shape=[1, 3], center_nm=[0, 0], pitch_nm=[100, 200])
case = dict(task="screens", wavelength_nm=600, n=1.5, dx_nm=200, dy_nm=200,
            ex=[[[0, 0]]], ey=[[[0, 1]]], field_unit_v_m=2,
            steps=[dict(gap_nm=100, save=True, detector=det),
                   dict(mask=[[[0.5, 0]]], gap_nm=100, detector=det)])
with session() as run:
    result = run(case)["result"]
    assert abs(complex(*result["saved"][0]["ey"][0][0])+1) < 1e-12
    watts = 4*1.5/(2*376.730313)*200**2*1e-18
    for i, plane in enumerate(result["diagnostics"]["planes"]):
        d = plane["detector"]
        assert d["pixel_coverage"] == [[0.5, 1, 0.5]]
        assert d["active_W"] is None and d["pixel_W"][0][0] is None
        assert math.isclose(d["covered_flux_W"][0], watts*0.25**i)
        assert math.isclose(d["pixel_W"][0][1], watts*0.25**i/2)

    rng = random.Random(54)
    def field():
        return [[[rng.random(), rng.random()] for _ in range(4)] for _ in range(3)]

    for dx in (125, 300):
        base = dict(task="waves", wavelength_nm=550, dx_nm=dx, dy_nm=270,
                    z_nm=30, ex=field(), ey=field())
        params = dict(field_unit_v_m=3, detector=dict(shape=[3, 4], center_nm=[1.5*dx, 270],
                      pitch_nm=[dx, 270], active_nm=[100, 230]))
        flux = run(dict(base, vector_flux=params))["result"]["vector_flux"]
        assert flux["detector"]["status"] == "covered"
        for y, row in enumerate(flux["detector"]["pixel_covered_flux_W"]):
            for x, z in enumerate(row):
                rect = dict(center=[x*dx, y*270], size=[100, 230])
                ref = run(dict(base, vector_flux=dict(field_unit_v_m=3, rectangle_nm=rect)))
                expected = ref["result"]["vector_flux"]["rectangle_flux_w"]
                assert abs(complex(*expected)-complex(*z)) < 1e-27
        del params["detector"]["active_nm"]
        flux = run(dict(base, vector_flux=params))["result"]["vector_flux"]
        assert math.isclose(flux["forward_w"], flux["detector"]["active_W"], rel_tol=1e-12)
    for bad in (dict(case, field_unit_v_m=None), dict(case, steps=[
            dict(gap_nm=1, detector=dict(det, active_nm=[200, 200]))])):
        try:
            run(bad)
        except ValueError:
            continue
        raise AssertionError(bad)
