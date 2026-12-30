"""Reachable periodic-drive witnesses and a cover in mean and amplitude."""
from .film_loads import _finite, _vector
from .guided_phase_weight import weighted_trap


def _rectangle(incident_W, peak_W, errors):
    from math import hypot
    if (not _finite(incident_W) or not _finite(peak_W) or peak_W < 0
            or not _vector(errors, 3) or min(errors) < 0):
        raise ValueError("need a nominal drive and three nonnegative absolute errors")
    a, b, c = errors
    means = [incident_W-a, incident_W+a]
    amplitudes = [max(0., peak_W-b), hypot(peak_W+b, c)]
    if means[0] < amplitudes[1]:
        raise ValueError("some allowed drives are negative")
    return means, amplitudes


def _split(interval, n):
    a, b = interval
    if a == b:
        return [(a, 0.)]
    return [(a+(i+.5)*(b-a)/n, .5*(b-a)/n) for i in range(n)]


def _refine(blocks, run, budget, scale):
    """Replace one undecided rectangle by its two closed halves per step."""
    history = []
    for _ in range(budget):
        choices = []
        for i, row in enumerate(blocks):
            if row["status"] in ("unique_in_box", "excluded"):
                continue
            dm, da = row["half_width_W"]
            if dm or da:
                choices.append((max(dm, da*scale), i, dm >= da*scale))
        if not choices:
            break
        _, i, by_mean = max(choices)
        parent = blocks.pop(i)
        history.append(parent)
        m, a = parent["mean_W"], parent["amplitude_W"]
        dm, da = parent["half_width_W"]
        for sign in (-.5, .5):
            if by_mean:
                child = run(m+sign*dm, a, dm/2, da)
            else:
                child = run(m, a+sign*da, dm, da/2)
            child["fraction"] = parent["fraction"]/2
            blocks.append(child)
    return history


def region(*, incident_W, peak_W, drive_errors_W, partitions, bisections=0,
           amplitude_scale=1., **settings):
    """Check opposite corners, then optionally cover the entire rectangle.

    partitions=[0,0] requests witnesses only. Each positive count specifies
    equal subdivisions in the respective coordinate. No monotonicity assumed.
    """
    if (not isinstance(partitions, (tuple, list)) or len(partitions) != 2
            or any(type(j) is not int or j < 0 for j in partitions)
            or (0 in partitions and any(partitions))):
        raise ValueError("use two positive partition counts or two zeros")
    if (type(bisections) is not int or bisections < 0 or (bisections and not any(partitions))
            or not _finite(amplitude_scale) or amplitude_scale <= 0):
        raise ValueError("check bisection budget, initial partitions and amplitude scale")
    means, amplitudes = _rectangle(incident_W, peak_W, drive_errors_W)

    def run(m, a, dm, da):
        row = weighted_trap(incident_W=m, peak_W=a, drive_errors_W=[dm, da, 0.],
                            phase_residual=True, align_peak=True, **settings)
        return dict(mean_W=m, amplitude_W=a, half_width_W=[dm, da], status=row["status"],
                    physical_front_peak_K=row["front_peak_K"] if row["status"] == "unique_in_box" else None)

    corners = [run(m, a, 0., 0.) for m, a in zip(means, amplitudes)]
    for sign, witness in zip((-1, 1), corners):
        witness["coefficients_W"] = [witness["mean_W"], max(0., peak_W+sign*drive_errors_W[1]),
                                     drive_errors_W[2] if sign > 0 else 0.]
    blocks = []
    if any(partitions):
        blocks = [run(m, a, dm, da) for m, dm in _split(means, partitions[0])
                  for a, da in _split(amplitudes, partitions[1])]
        for row in blocks:
            row["fraction"] = 1/len(blocks)
    history = _refine(blocks, run, bisections, amplitude_scale)
    unresolved = sum(row["fraction"] for row in blocks if row["status"] not in ("unique_in_box", "excluded"))
    status = "unresolved_region"
    peak = None
    observed = {r["status"] for r in corners+blocks}
    if blocks and all(r["status"] == "unique_in_box" for r in blocks):
        status = "inconsistent" if "excluded" in observed else "unique_per_drive"
        if status == "unique_per_drive":
            peak = [min(r["physical_front_peak_K"][0] for r in blocks),
                    max(r["physical_front_peak_K"][1] for r in blocks)]
    elif blocks and all(r["status"] == "excluded" for r in blocks):
        status = "inconsistent" if "unique_in_box" in observed else "excluded"
    elif {r["status"] for r in corners} == {"excluded", "unique_in_box"}:
        status = "mixed_witnesses"
    return dict(status=status, physical_front_peak_K=peak, mean_W=means, amplitude_W=amplitudes,
                corners=corners, blocks=blocks, subdivided=history,
                unresolved_fraction=unresolved if blocks else None)
