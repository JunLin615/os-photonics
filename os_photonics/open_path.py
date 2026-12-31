"""Fixed-scale infinite-cladding rectangular hybrid modes."""
import json
import math
import sys

from . import solve as kernels


def _positive(x):
    return type(x) in (int, float) and math.isfinite(x) and x > 0


def solve(*, wavelengths_nm, core_nm, scale_nm, polarization, n_core, n_clad,
          length_nm, min_overlap, degree=8, alpha_power_m_inv=0):
    """Track the leading witness of one symmetry along increasing vacuum wavelength."""
    w = wavelengths_nm
    if (not isinstance(w, list) or not w or not all(map(_positive, w))
            or any(a >= b for a, b in zip(w, w[1:]))
            or not _positive(min_overlap) or min_overlap > 1
            or any(not (_positive(x) or (type(x) in (int, float) and x == 0))
                   for x in (length_nm, alpha_power_m_inv))):
        raise ValueError("require increasing wavelengths, overlap in (0,1], nonnegative length and loss")

    def indices(x):
        if _positive(x):
            return [x]*len(w)
        if isinstance(x, list) and len(x) == len(w) and all(map(_positive, x)):
            return x
        raise ValueError("supply a positive constant or one index per wavelength")

    cases = [dict(task="rectbound", wavelength_nm=l, n_core=a, n_clad=b, core_nm=core_nm,
                  scale_nm=scale_nm, degree=degree, polarization=polarization)
             for l, a, b in zip(w, indices(n_core), indices(n_clad))]
    rows = []
    last = None
    segment = 0
    for item in kernels(cases):
        r = item["result"]
        l = r["wavelength_nm"]
        row = dict(wavelength_nm=l, status=r["status"], through=None, trial=r,
                   overlap=None, group_index=None, beta2_fs2_mm=None, segment=None)
        rows.append(row)
        if r["status"] != "bound_witness":
            last = None
            continue
        mode = r["fine"]
        h = [c[k] for c in mode["H_series_A_m"] for k in ("Hx", "Hy")]
        norm = math.hypot(*h)
        h = [x/norm for x in h]
        if last is not None:
            dot = math.fsum(x*y for x, y in zip(last, h))
            row["overlap"] = min(1., abs(dot))
            if abs(dot) < min_overlap:
                row["status"] = "ambiguous"
                last = None
                continue
            if dot < 0:
                h = [-x for x in h]
                for c in mode["H_series_A_m"]:
                    c["Hx"], c["Hy"] = -c["Hx"], -c["Hy"]
        else:
            segment += 1
        last = h
        beta = math.tau * mode["n_eff"] / l
        phase = beta * length_nm
        gain = math.exp(-.5*alpha_power_m_inv*length_nm*1e-9)
        row.update(status="solved", n_eff=mode["n_eff"], beta_rad_nm=beta,
                   phase_rad=phase, segment=segment,
                   through=[gain*math.cos(phase), gain*math.sin(phase)])
    # Local quadratic interpolation in angular frequency, including material dispersion.
    c = 299.792458  # nm/fs
    for a, b, d in zip(rows, rows[1:], rows[2:]):
        if b["segment"] is None or not a["segment"] == b["segment"] == d["segment"]:
            continue
        x, y, z = [math.tau*c/t["wavelength_nm"] for t in (a,b,d)]
        if x == y or y == z:
            raise ValueError("unresolved frequency spacing")
        hi = (a["beta_rad_nm"]-b["beta_rad_nm"])/(x-y)
        lo = (b["beta_rad_nm"]-d["beta_rad_nm"])/(y-z)
        b["group_index"] = c*(hi*(y-z)+lo*(x-y))/(x-z)
        b["beta2_fs2_mm"] = 2e6*(hi-lo)/(x-z)
    count = sum(r["through"] is not None for r in rows)
    return dict(status="solved" if count == len(rows) else "partial" if count else "unresolved",
                solved=count, samples=rows, phase="exp(-iwt)", power_unit="W")


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
