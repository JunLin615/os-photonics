"""Synthetic complementary-port probe counts, independent of pump predictions."""
from cmath import exp
from math import pi
from os_photonics import session
from os_photonics.patch_phase import solve
from patch_pumps import pump, reference


def experiment(path, count, zero=1e-7, loss=1e-10):
    def port(n):
        return dict(count=n+100, dark_count=1000, duration_ratio=10)
    frames = []
    for bias in (0, .25):
        phase = exp(2j*pi*(bias+path/633e-9))
        difference = round(count*abs((1-phase)/2)**2)
        total = round(count*abs((1+phase)/2)**2)
        frames.append(dict(bias_turns=bias, visibility=[1-loss, 1], response_ratio=[1-1e-6, 1+1e-6],
                           difference=port(difference), sum=port(total)))
    return dict(source="synthetic paired probe", kind="synthetic", wavelength_nm=633,
                prior_m=[-1e-10, 1e-10], zero_turns=[-zero, zero], frames=frames, alpha=.05,
                max_arcs=64, stationary=True, simultaneous=True, unsaturated=True,
                linear_poisson=True, stable_background=True)


def control():
    # Independent zero correction would allow both paths. A single
    # additive zero cannot reconcile settings with disjoint phases.
    plus, minus = [experiment(v, 8*10**11, 4e-5) for v in (10e-12, -10e-12)]
    mixed = dict(plus, frames=[plus["frames"][1], minus["frames"][1]])
    out = solve(**mixed)
    assert out["status"] == "incompatible"
    assert all(any(a <= 0 <= b for a, b in item["regions_m"]) for item in out["steps"])
    many = dict(plus, prior_m=[-1e-6, 1e-6])
    aliases = solve(**many)["regions_m"]
    assert len(aliases) == 3
    for n in (-1, 0, 1):
        assert any(a <= 10e-12+n*633e-9 <= b for a, b in aliases)
    assert solve(**dict(many, max_arcs=1))["status"] == "unresolved"
    assert solve(**dict(plus, stationary=False))["status"] == "unresolved"
    for frame in plus["frames"]:
        for name in ("difference", "sum"):
            frame[name].update(count=0, dark_count=0)
    assert solve(**plus)["status"] == "unresolved"


def study(run):
    target = reference(pump(610, run))
    path = sum(target)/2
    for args in ((10**10,), (8*10**11,), (8*10**11, 1e-5), (8*10**11, 1e-7, 1e-6)):
        data = experiment(path, *args)
        result = solve(**data)
        assert result["status"] == "bounded"
        for index, item in enumerate([*result["steps"], result]):
            ranges = item["regions_m"]
            assert any(a <= path <= b for a, b in ranges)
            wrong = max(abs(v/t-1) for region in ranges for v in region for t in target)
            assert (max(b for _, b in ranges) < 0) == (index != 0)
            passed = index != 0 and args in ((8*10**11,), (8*10**11, 1e-7, 1e-6))
            assert (wrong <= .05) == passed
            print(args, ranges, wrong)


if __name__ == "__main__":
    control()
    with session() as run:
        study(run)
