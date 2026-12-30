"""Synthetic common pump error in a reflected balanced interferometer."""
from cmath import exp
from math import pi
from os_photonics import session
from os_photonics.film_probe import patch_probe
from os_photonics.patch_fringe import patch_fringe
from patch_observable import guided_model, rectangle


def check():
    # Exactly one turn at unit gain, with maximum inside the interval.
    case = dict(wavelength_nm=1953125, full_opd_m=1/512, retained_opd_m=0,
                pump_gain=[0, 1], bias_turns=0)
    assert patch_fringe(**case)["shared_delta"] == [0, 1]
    for gain in ([.9, 1.1], [0, 1e10]):
        same = dict(case, pump_gain=gain, retained_opd_m=case["full_opd_m"])
        assert patch_fringe(**same)["shared_delta"] == [0, 0]
        opposite = dict(same, full_opd_m=-case["full_opd_m"])
        assert patch_fringe(**opposite)["shared_delta"] == [0, 0]
    for bad in (dict(wavelength_nm=0), dict(pump_gain=[1, .5]), dict(subdivisions=True),
                dict(full_opd_m=float("nan")), dict(bias_turns=float("inf"))):
        try:
            patch_fringe(**dict(case, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)


def forward(run, n):
    model, length, left, right = guided_model(run, n)
    area = length**2
    top = model["observe"]

    def direct(width, gain):
        out = patch_probe(source="synthetic partially illuminated front",
                          footprint=rectangle(0, width*length, length), normal_z=-1,
                          origin_m=[0, 0, 0], flux_W_m2=[.25*gain/area]*4,
                          traction_Pa=[[0, 0, .75*gain/(299792458*area)]]*4, **model)
        assert out["status"] == "computed"
        probe = out["probe"]
        assert abs(probe["power_projection"]["mapped_W"]-.25*gain*width) < 1e-13
        assert abs(probe["force_projection"]["mapped_N"][2]-.75*gain*width/299792458) < 1e-21
        def difference(wave):
            d = wave["opd_m"]
            return d[top.index(right)]-d[top.index(left)]
        return {k: difference(w) for k, w in probe["wavefront"].items()}

    return direct


def compare(run):
    direct = forward(run, 2)
    widths = (5/8, 9/16)
    full, retained = [direct(w, 1) for w in widths]
    print("Differential OPD (m)", full, retained)
    replay = [[direct(w, gain) for w in widths] for gain in (.9, .95, 1.05, 1.1)]
    for bias in (0, .25):
        case = dict(full_opd_m=full["joint"], retained_opd_m=retained["joint"],
                    wavelength_nm=633, pump_gain=[.9, 1.1], bias_turns=bias)
        report = patch_fringe(**case)
        print("Bias (turns)", bias, report)
        lo, hi = report["shared_delta"]
        u, v = report["independent_delta"]
        assert u < 0 < v and lo*hi > 0
        def dark(d):
            return abs((1-exp(2j*pi*(bias+d/633e-9)))/2)**2
        for a, b in replay:
            value = dark(a["joint"])-dark(b["joint"])
            # Compare forward solves and complex fields with a separate
            # allowance for numerical solver and phasor rounding errors.
            assert lo-1e-14 <= value <= hi+1e-14
        if not bias:
            additive = sum(dark(full[k])-dark(retained[k]) for k in ("heat", "force"))
            print("Adding separate changes", additive)
            assert not lo <= additive <= hi


if __name__ == "__main__":
    check()
    with session() as run:
        compare(run)
