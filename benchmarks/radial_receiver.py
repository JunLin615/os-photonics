"""Fixed complex gain challenge for #903. See docs/radialsphere.md."""
from radial_reference import reference, request
from os_photonics import solve
from os_photonics.complex_gain import compare


def receiver():
    truth = [reference(532, 142.08, .001, counter=z) for z in (1j, -1j)]
    grid = [(dr,d) for dr in (-.02,0,.02) for d in (-.001,0,.001)]
    cases = [dict(request(532, 142.08+dr, d), counter=dict(amplitude=[0, sign]))
             for dr,d in grid for sign in (1,-1)]
    rows = iter(solve(cases))
    print("dR_nm d force S1 separate_fit shared_fit joint")
    for dr,d in grid:
        readings = []
        for ref,split in zip(truth, ("fit", "holdout")):
            js = next(rows)["result"]["standing"]
            if split == "fit":
                force = bool(abs(js["longitudinal_N"]-ref["force"]) <= 3e-22)
            for key, z in zip(("S1", "S2"), ref["amplitude"][1]):
                readings.append(dict(split=split, predicted=js["angular"][1][key],
                                     observed=[float(z.real), float(z.imag)], error=.0001))
        settings = dict(source="synthetic, common receiver", gain_center=[1,0], gain_error=.001)
        single = compare(**settings, readings=readings[:1]+readings[2:])
        report = compare(**settings, readings=readings)
        print(dr, d, force, single["fit_gain"] is not None, report["independent_fit"],
              report["fit_gain"] is not None, report["status"])


if __name__ == "__main__":
    receiver()
