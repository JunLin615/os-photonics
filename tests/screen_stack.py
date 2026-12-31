"""A tilted Fourier order, refraction, coating loss and a second local film."""
from cmath import exp
from math import pi, isclose, sqrt, asin, degrees
from os_photonics import session

w = 500
angle = degrees(asin(.5))
phase = [exp(2j*pi*i/5) for i in range(5)]
field = [[[v.real, v.imag] for v in phase]]
zero = [[[0, 0]]*5]
layers = [dict(n=[2, .1], thickness_nm=80)]
steps = [dict(stack=dict(layers=layers, exit_n=1.5), gap_nm=250, save=True,
              detector=dict(shape=[1, 1], pitch_nm=[1000, 200], center_nm=[400, 0])),
         dict(film_map=dict(stacks=[[], [dict(n=1.5, thickness_nm=50)]],
                            labels=[[0]*5]), gap_nm=0)]
with session() as run:
    for pol in "sp":
        case = dict(task="screens", steps=steps, wavelength_nm=w, field_unit_v_m=12,
                    dx_nm=200, dy_nm=200, ex=field if pol=="p" else zero,
                    ey=field if pol=="s" else zero)
        result = run(case)["result"]
        film = run(dict(task="film", angle_deg=angle, wavelength_nm=w,
                        polarization=pol, layers=layers, substrate_n=1.5))["result"]
        key = "ex" if pol=="p" else "ey"
        first = result["saved"][0]
        assert first["reflection"]["z_nm"] == 0 and first["z_nm"] == 330
        assert result["z_nm"] == 380
        assert abs(complex(*first["reflection"][key][0][0])-complex(*film["r"])) < 1e-12
        expected = complex(*film["t"])*exp(1j*pi*sqrt(2))
        assert abs(complex(*first[key][0][0])-expected) < 1e-12
        assert abs(complex(*result[key][0][0])-expected*exp(.3j*pi)) < 1e-12
        p = result["diagnostics"]["planes"][0]
        s = p["stack"]
        assert isclose(s["T"], film["T"]) and isclose(s["A"], film["A"])
        assert isclose(s["transmitted_W"], p["detector"]["active_W"])
        assert isclose(s["input_W"], s["transmitted_W"]+s["reflected_W"]+sum(s["layer_absorbed_W"]))
