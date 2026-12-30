"""Energy accounting, limiting inputs and nested contact iterations."""
from flint import arb, ctx
from os_photonics.guided_pulse_contact import compare


def run():
    case = dict(peak_mW=600, on_ns=100, period_ns=50000)
    with ctx.workprec(128):
        row = compare(**case)
        assert row["status"] == "bounded"
        stack = support = float(arb(row["initial"]["rise_K"]))
        for item in row["history"]:
            assert item["contact_mW"] >= 100.5*stack-1e-10
            assert item["contact_mW"]*item["width_ns"]/1000 >= float(arb(item["energy_nJ"]))
            assert float(arb(item["support_K"])) <= support+1e-12
            assert float(arb(item["stack_K"])) <= stack+1e-12
            support, stack = (float(arb(item[key])) for key in ("support_K", "stack_K"))
            assert support <= stack
        for arg in (dict(on_ns=0), dict(peak_mW=0)):
            dark = compare(**dict(case, **arg))
            assert arb(dark["history"][-1]["stack_K"]) == 0
        assert compare(**dict(case, on_ns=50000))["status"] == "unresolved"


if __name__ == "__main__":
    run()
