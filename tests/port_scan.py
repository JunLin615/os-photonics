"""Two isolated holdouts disagree only through the spectral slope constraint."""
from copy import deepcopy
from os_photonics.utilities import guide
from os_photonics.port_scan import solve

args = guide("port_scan")["example"]
if solve(**args)["status"] != "missing_dependency":
    for reverse in (False, True):
        for slope in (0., .4, 1.):
            case = deepcopy(args)
            if not reverse:
                case["request"][1]["holdout"][0]["outgoing"][0][0] = .3
            result = solve(**dict(case, slope_per_Hz=slope*1e-12))
            assert result["training"]["status"] == "unresolved"
            assert all(r["status"] == "unresolved" for r in result["single"])
            assert (result["status"] == "excluded") == (reverse and slope <= .4)
            assert result["wavelength_nm"]["b501"] == 501
    for bad in [dict(channels=["B", "A"]), dict(reference_planes_nm=[1, 0]),
                dict(trials=args["request"][0]["trials"])]:
        case = deepcopy(args)
        case["request"][1].update(bad)
        try:
            solve(**case)
        except ValueError:
            continue
        raise AssertionError(bad)
