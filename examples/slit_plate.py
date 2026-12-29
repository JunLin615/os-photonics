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
                                  waist_nm=300000, slit_nm=slit, angular_samples=128,
                                  slit_shift_nm=[-50000,50000]))
    answers = solve(cases)
    reports = []
    for offset in (0, 4):
        rows, scans, errors = [], [], []
        for i in range(offset, offset+4):
            result = answers[i]["result"]
            angular = result["angular"]
            if result["status"] != "sampled":
                raise ValueError("Unresolved collection grid")
            stack = cases[i]["stack"]
            scans.append(angular['slit_T_shift_samples'])
            errors.append(angular['slit_T_shift_error'])
            rows.append(dict(wavelength_nm=stack["wavelength_nm"], polarization=stack["polarization"],
                             shift_band=angular["slit_T_shift_band"],
                             collected=angular["slit_T"], whole=angular["T"],
                             grid_change=angular["change"], minus_rigid=angular["minus_rigid"]["slit_T"]))
        # Independent lines and orthogonal polarizations add in power.
        s, p, a, b = [r["collected"] for r in rows]
        signal_W = 1e-6*(a+b)/2
        limit = (.1*signal_W/1e-3-s)/(p-s)
        ratios = [1e-3*((1-x)*s+x*p)/signal_W for x in (.02, .03)]
        # Constraint pump - 0.1 signal, evaluated at one physical position.
        coeff = [.973e-3,.027e-3,-.05e-6,-.05e-6]
        gap = [sum(c*v for c,v in zip(coeff,point)) for point in zip(*scans)]
        error = sum(abs(c)*e for c,e in zip(coeff,errors))
        independent = [sum(c*r["shift_band"][j if c>0 else 1-j]
                           for c,r in zip(coeff,rows)) for j in (0,1)]
        reports.append(dict(slit_nm=cases[offset]["slit_nm"], rows=rows, signal_W=signal_W,
                            shared_gap_W=[min(gap)-error,max(gap)+error],
                            independent_gap_W=independent,shift_nm=[-50000,50000],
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
    assert aligned["shared_gap_W"][1] < -1.2e-9
    assert aligned["independent_gap_W"][0] < 0 < aligned["independent_gap_W"][1]
    print(json.dumps(dict(misplaced=misplaced, aligned=aligned), allow_nan=False))
