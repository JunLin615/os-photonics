"""Synthetic finite-slit control for detector_redesign.py's nominal plate."""
import json
import sys

from os_photonics import solve


def compare(table):
    device = table["device"]
    if (device["coherence"] != 0 or len(device["layers"]) != 32
            or device["substrate_thickness_nm"] != 1e6):
        raise ValueError("Expected nominal detector_redesign.py export")
    # Reuse the prescription only. Power rows have no phase information.
    source = "synthetic coherent lines on nominal doubled D490"
    cases = []
    for slit in ([-150000, 150000], [380000, 680000]):
        for wavelength in (532, 687.25):
            for pol in ("s", "p"):
                stack = dict(device, coherence=1, angle_deg=45, wavelength_nm=wavelength,
                             polarization=pol)
                cases.append(dict(task="walkoff", stack=stack, source=source,
                                  waist_nm=300000, slit_nm=slit, angular_samples=128))
    answers = solve(cases)
    reports = []
    for offset in (0, 4):
        rows = []
        for i in range(offset, offset+4):
            result = answers[i]["result"]
            angular = result["angular"]
            if result["status"] != "sampled":
                raise ValueError("Unresolved collection grid")
            stack = cases[i]["stack"]
            rows.append(dict(wavelength_nm=stack["wavelength_nm"], polarization=stack["polarization"],
                             collected=angular["slit_T"], whole=angular["T"],
                             grid_change=angular["change"], minus_rigid=angular["minus_rigid"]["slit_T"]))
        # Independent lines and orthogonal polarizations add in power.
        s, p, a, b = [r["collected"] for r in rows]
        signal_W = 1e-6*(a+b)/2
        limit = (.1*signal_W/1e-3-s)/(p-s)
        ratios = [1e-3*((1-x)*s+x*p)/signal_W for x in (.02, .03)]
        reports.append(dict(slit_nm=cases[offset]["slit_nm"], rows=rows, signal_W=signal_W,
                            pump_p_fraction_at_10pct=limit, ratios_at_2_and_3pct=ratios))
    return reports


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        misplaced, aligned = compare(json.load(stream))
    assert misplaced["signal_W"] < 5e-9
    assert .54e-6 < aligned["signal_W"] < .56e-6
    assert .027 < aligned["pump_p_fraction_at_10pct"] < .028
    low, high = aligned["ratios_at_2_and_3pct"]
    assert low < .1 < high
    print(json.dumps(dict(misplaced=misplaced, aligned=aligned), allow_nan=False))
