"""Check outward jitter and width transfer with a rational quantile integral."""
from fractions import Fraction as F
from os_photonics.guided_gate_rounding import expanded
from os_photonics.guided_trace_report import example, assess


def run():
    case = example()
    gate = {k: v for k, v in case["settings"].items() if k not in ("bits", "segments", "subdivisions")}
    for n in (0, 1, 100, 500, 600, 1000):
        r = F(n, 10**9)
        kwargs = dict(center_ns=n, width_ns=n, reading_uW=n)
        proxy = expanded(gate, **kwargs, shift=True)
        additive = expanded(gate, **kwargs)
        for old, new, wide in zip(gate["readings"], proxy, additive, strict=True):
            assert new[2] >= F(old[2])+r
            assert new[4] <= wide[4]
            for width in (F(old[1])-r, F(old[1])+r):
                distance = abs(width-F(new[1]))/4
                cost = F(old[4])+F(n, 10**6)+F(gate["gain"][1])*F(gate["slew_W_s"])*distance
                assert new[4] >= cost
        if not n:
            assert proxy == gate["readings"]
    row = assess(**case, rounding=dict(kwargs, shift=True))
    assert row["outer_readings"] == proxy and row["input"]["settings"] == case["settings"]
    try:
        expanded(gate, center_ns=10**9, width_ns=0, reading_uW=0, shift=True)
    except ValueError:
        return
    raise AssertionError("nonpositive width allowed")


if __name__ == "__main__":
    run()
