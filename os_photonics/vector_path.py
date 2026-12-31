"""Matched propagation on one field-tracked PEC channel branch."""
import json
from math import cos, exp, isfinite, sin, ulp
import sys

from . import solve as kernel


def solve(*, wavelengths_nm, reference_wavelength_nm, spacing_nm, index_grid, count, order,
          length_nm, relative_error, n_eff_error, error_source, min_overlap=.8, alpha_power_m_inv=0):
    """Track a reference mode against each fixed-grid spectral sample."""
    if (not isinstance(wavelengths_nm, list) or not wavelengths_nm
            or any(type(w) not in (int, float) or not isfinite(w) or w <= 0
                   for w in [reference_wavelength_nm, *wavelengths_nm])
            or len(set(wavelengths_nm)) != len(wavelengths_nm)):
        raise ValueError("require distinct positive vacuum wavelengths in nm")
    if (type(count) is not int or type(order) is not int or not 0 <= order < count <= 4
            or not isinstance(error_source, str) or not error_source.strip()
            or any(type(x) not in (int, float) or not isfinite(x) or x < 0
                   for x in (length_nm, alpha_power_m_inv, relative_error, n_eff_error, min_overlap))
            or relative_error >= 1 or min_overlap > 1):
        raise ValueError("invalid order, propagation or error model")
    grid = list(dict.fromkeys([reference_wavelength_nm, *wavelengths_nm]))
    results = kernel([dict(task="vectorchannel", wavelength_nm=w, spacing_nm=spacing_nm,
                           index_grid=index_grid, count=count) for w in grid])
    boxes = {w: r["result"] for w, r in zip(grid, results)}

    def basis(w):
        return dict(wavelength_nm=w, spacing_nm=spacing_nm, source="vectorchannel PEC",
                    channels=[f"mode{i}" for i in range(count)], port_ids=["end"]*count,
                    reference_planes_nm=[0]*count, modes=[
                        dict(m, relative_error=relative_error, n_eff_error=n_eff_error)
                        for m in boxes[w]["modes"]])

    available = [w for w in wavelengths_nm if len(boxes[w]["modes"]) == count]
    reference_ok = len(boxes[reference_wavelength_nm]["modes"]) == count
    checks = [dict(task="porttrack", reference=basis(reference_wavelength_nm), target=basis(w),
                   error_source=error_source, min_overlap=min_overlap) for w in available if reference_ok]
    matches = iter(kernel(checks) if checks else [])
    samples = []
    solved = 0
    for w in wavelengths_nm:
        box = boxes[w]
        row = dict(wavelength_nm=w, through=None, diagnostics=box["diagnostics"])
        samples.append(row)
        if not reference_ok or w not in available:
            row.update(status="incomplete_basis" if reference_ok else "incomplete_reference")
            continue
        match = next(matches)["result"]
        row.update(alignment=match)
        if match["status"] != "matched":
            row.update(status="unresolved_assignment")
            continue
        mode = box["modes"][match["matches"][order]["target_index"]]
        phase = mode["beta_rad_m"]*(length_nm*1e-9)
        amplitude = exp(-alpha_power_m_inv*(length_nm*1e-9)/2)
        if not isfinite(phase) or ulp(phase) >= 1 or amplitude == 0:
            row.update(status="unresolved_propagation")
            continue
        row.update(status="propagating_box_mode", phase_rad=phase,
                   through=[amplitude*cos(phase), amplitude*sin(phase)],
                   mode={k: v for k, v in mode.items() if k != "fields"})
        solved += 1
    status = "solved" if solved == len(samples) else "partial" if solved else "unavailable"
    return dict(status=status, method="tracked-pec-path", samples=samples,
                reference_wavelength_nm=reference_wavelength_nm, reference_order=order,
                reference_diagnostics=boxes[reference_wavelength_nm]["diagnostics"],
                length_nm=length_nm, alpha_power_m_inv=alpha_power_m_inv)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
