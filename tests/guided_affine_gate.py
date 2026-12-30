"""Rational affine feasibility on the shutter hull and nonlinear controls."""
from fractions import Fraction as F
from importlib.util import find_spec
from os_photonics.guided_gate_fit import affine_fit
from os_photonics.guided_trace_csv import HEADER, example, parse, margins, evaluate


def run():
    case = example()
    del case["gates_csv"]
    case["settings"].update(gain=[1., 1.], offset_W=[0., 0.], slew_W_s=1000.)

    def fit(text, slew):
        return affine_fit(parse(text), [1., 1.], [0., 0.], F(slew), F(1))

    for sign in (-1, 1):
        gates = [f"{t},{w},0,{800000+sign*t},0" for t, w in
                 ((-100000, 3000), (0, 2000), (100000, 5000))]
        data = HEADER+"\n"+"\n".join(gates)
        answer = fit(data, 1000)
        assert answer["reading_slope_W_s"] == [str(sign*1000)]*2
        assert list(margins(parse(data), answer)) == [0, 0, 0]
        assert fit(data, F(999999, 1000)) is None
        result = evaluate(**case, gates_csv=data)
        if find_spec("flint") is None:
            assert result["status"] == "missing_dependency"
        else:
            assert result["gate_margin_W"] == ["0"]*3
    negative = HEADER+"\n0,1000,0,0,0\n1000000,1000,0,1000000,0"
    assert fit(negative, 1000) is None
    tent = HEADER+"\n0,1000,0,500000,100\n100000,1000,0,550000,100\n200000,1000,0,500000,100"
    assert fit(tent, 1000) is None
    report = evaluate(**case, gates_csv=tent)
    if all(find_spec(pkg) is not None for pkg in ("flint", "scipy", "numpy")):
        assert report["compatibility"]["status"] == "witness"
    else:
        assert report["status"] == "missing_dependency"


if __name__ == "__main__":
    run()
