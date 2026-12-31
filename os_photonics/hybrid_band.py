"""Reference-aligned whole-plane guide scattering at discrete frequencies."""
from fractions import Fraction
import json
import sys

from .hybrid_facet import np, solve as facet, _positive, _pair_complex
from .touchstone import _hz


def _align(reference, current, groups):
    """Rotate only within a repeated eigenvalue on the same end."""
    transform = np.eye(len(current))
    scores = []
    start = 0
    for width in groups:
        block = slice(start, start + width)
        a, b = (np.column_stack(v[block]) for v in (reference, current))
        qa, qb = (np.linalg.qr(m)[0] for m in (a, b))
        scores.append(float(np.linalg.svd(qa.T @ qb, compute_uv=False)[-1]))
        u, _, vt = np.linalg.svd(b.T @ a)
        transform[block, block] = u @ vt
        start += width
    return transform, scores


def _rotate(matrix, transform):
    values = np.array([[complex(*z) for z in row] for row in matrix])
    return [list(map(_pair_complex, row)) for row in transform.T @ values @ transform]


def solve(*, source, frequencies_Hz, parameters, min_overlap, reference_ohm=50):
    """Anchor labels at the highest frequency. No extrapolation over mode changes."""
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    if (not isinstance(source, str) or not source.strip() or not _positive(reference_ohm)
            or not _positive(min_overlap) or min_overlap > 1 or not isinstance(parameters, dict)
            or set(parameters) - {"left","right","scale_nm","terms","polarization","layers"}
            or not isinstance(frequencies_Hz, list) or not frequencies_Hz):
        raise ValueError("require source, facet parameters, frequencies, positive ohms and overlap in (0,1]")
    frequencies = sorted(map(_hz, frequencies_Hz), key=Fraction, reverse=True)
    waves = [float(299792458000000000/Fraction(f)) for f in frequencies]
    if len(set(waves)) != len(waves):
        raise ValueError("frequencies must resolve distinct wavelengths")
    samples = []
    reference = None
    table = dict(source=source, model="hybrid_band", parameters=parameters, power_unit="W",
                 reference_ohm=str(Fraction(str(reference_ohm))))
    for hz, wave in zip(frequencies, waves):
        row = dict(frequency_Hz=hz, wavelength_nm=wave, S=None)
        samples.append(row)
        current = []
        try:
            report = facet(**parameters, wavelength_nm=wave, _traces=current)
        except (ValueError, np.linalg.LinAlgError) as exc:
            if not str(exc).startswith("unresolved") and not isinstance(exc, np.linalg.LinAlgError):
                raise
            row.update(status="unresolved", reason=str(exc))
            continue
        trial = report["fine"]
        row.update(status=report["status"], ports=trial["ports"], diagnostics=trial["diagnostics"])
        if report["status"] != "computed":
            continue
        signature = [d["multiplicities"] for d in trial["diagnostics"]]
        if hz == frequencies[0]:
            reference = current
            groups = signature
            sides = [p["side"] for p in trial["ports"]]
            table.update(channels=[f"{s}{i}" for s in ("left","right") for i in range(sides.count(s))],
                         reference_planes_nm=[report["reference_planes_nm"][int(s=="right")] for s in sides])
            rotation, scores = np.eye(len(current)), [1.0]*len(sum(groups, []))
        elif reference is None or signature != groups:
            row.update(status="missing_reference" if reference is None else "changed_subspace")
            continue
        else:
            rotation, scores = _align(reference, current, sum(groups, []))
        row.update(min_cosines=scores, local_from_reference=rotation.tolist())
        if min(scores) < min_overlap:
            row.update(status="weak_overlap")
            continue
        row.update(status="solved", channels=table["channels"], power_unit="W",
                   reference_planes_nm=table["reference_planes_nm"], S=_rotate(trial["S"], rotation),
                   radiation={k:_rotate(g,rotation) for k,g in trial["radiation"].items()},
                   absorption=[_rotate(g,rotation) for g in trial["absorption"]])
        if "volumes" in trial:
            row["volumes"] = [None if volume is None else dict(volume,
                absorption=[_rotate(g,rotation) for g in volume["absorption"]],
                outside=_rotate(volume["outside"],rotation)) for volume in trial["volumes"]]
        matrix = np.array(trial["S"])
        row["passive"] = bool(np.linalg.norm(matrix[:,:,0]+1j*matrix[:,:,1], 2) <= 1+1e-7)
    count = sum(r["status"] == "solved" for r in samples)
    return dict(status="solved" if count == len(samples) else "partial" if count else "unresolved",
                solved=count, samples=samples, uncovered=[], phase="exp(-iwt)", power_unit="W",
                basis="orthogonal_power_waves", tables=[table], reference_Hz=frequencies[0],
                min_overlap=min_overlap)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
