"""Independent gate shifts required at a saturated optical slew."""
from fractions import Fraction as F
from importlib.util import find_spec
from os_photonics.guided_gate_fit import affine_fit, shifted_fit
from os_photonics.guided_trace_csv import HEADER, example, parse, margins, evaluate


def run():
    case = example()
    case["settings"].update(gain=[1., 1.], offset_W=[0., 0.], slew_W_s=1000.)
    args = ([1., 1.], [0., 0.], F(1000), F(1))
    for sign in (-1, 1):
        gates = [f"{t},{w},10000,{800000+sign*(t+d)},0" for t, w, d in
                 ((-100000, 3000, -10000), (0, 2000, -5000), (100000, 5000, 10000))]
        data = HEADER+"\n"+"\n".join(gates)
        rows = parse(data)
        assert affine_fit(rows, *args) is None
        assert shifted_fit(parse(data.replace(",10000,", ",9999,")), *args) is None
        fit = shifted_fit(rows, *args)
        assert fit["jitter_s"] == ["-1/100000", "-1/200000", "1/100000"]
        assert list(margins(rows, fit)) == [0, 0, 0]
        report = evaluate(**dict(case, gates_csv=data))
        if find_spec("flint") is None:
            assert report["status"] == "missing_dependency"
        else:
            assert report["gate_margin_W"] == ["0"]*3
            assert report["compatibility"]["jitter_s"] == fit["jitter_s"]
    nonlinear = HEADER+"\n0,1,1,500000,0\n100000,1,1,550000,0\n200000,1,1,500000,0"
    assert shifted_fit(parse(nonlinear), *args) is None


if __name__ == "__main__":
    run()
