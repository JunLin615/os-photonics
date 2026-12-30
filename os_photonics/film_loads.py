"""Vacuum thin-film point heat and momentum from two-sided illumination."""
from math import cos, fsum, hypot, isfinite, radians, sin, sqrt

from . import solve


def _finite(x):
    return type(x) in (float, int) and isfinite(x)


def _vector(x, count):
    return isinstance(x, (list, tuple)) and len(x) == count and all(map(_finite, x))


def _patch(*, point_m, normal, tangent, layers, wavelength_nm, angle_deg,
           polarization, front_W, rear_W, gamma):
    if not all(_vector(x, 3) for x in (point_m, normal, tangent)):
        raise ValueError("expected finite bench triples")
    if (abs(hypot(*normal)-1) > 1e-12 or abs(hypot(*tangent)-1) > 1e-12
            or abs(fsum(a*b for a, b in zip(normal, tangent))) > 1e-12):
        raise ValueError("expected orthonormal front outward normal and tangent")
    if (not all(_finite(p) and p >= 0 for p in (front_W, rear_W))
            or not 0 < front_W + rear_W < float('inf')
            or not _vector(gamma, 2) or hypot(*gamma) > 1):
        raise ValueError("expected positive total power and coherence in the unit disk")
    # <a* b> = sqrt(Pf Pb) gamma. Normalize by incident power so that the
    # unit-width solver returns fractions, even for a very dim sample.
    total = front_W + rear_W
    a, b = sqrt(front_W/total), sqrt(rear_W/total)
    g = hypot(*gamma)
    modes = [[[a, 0], [b*gamma[0], b*gamma[1]]]]
    if g < 1 and b:
        modes.append([[0, 0], [b*sqrt((1-g)*(1+g)), 0]])
    return [dict(task="filmports", layers=layers, incident_n=1, substrate_n=1,
                 wavelength_nm=wavelength_nm, angle_deg=angle_deg,
                 polarization=polarization, incident=m) for m in modes if any(map(any, m))]


def film_loads(*, source, patches, run=solve):
    """Return paired OS Physics point inputs. See docs/film_loads.md for conventions."""
    if not isinstance(patches, (list, tuple)) or not patches or not isinstance(source, str) or not source.strip():
        raise ValueError("supply provenance and illuminated patches")
    problems = [_patch(**p) for p in patches]
    rows = iter(run([q for modes in problems for q in modes]))
    samples, powers, forces = [], [], []
    for patch, modes in zip(patches, problems):
        cases = [next(rows)["result"] for _ in modes]
        front, rear = patch["front_W"], patch["rear_W"]
        total = front + rear
        error = fsum(abs(r["balance_error_W_m"]) for r in cases)
        if error > 1e-9 or not all(r["passive"] for r in cases):
            raise ValueError("unresolved passive two-port balance")
        layers = [total*fsum(col) for col in zip(*(r["layer_W_m"] for r in cases))]
        if any(not isfinite(p) or p < 0 for p in layers):
            raise ValueError("unresolved layer dissipation")
        heat = fsum(layers)
        out = [total*fsum(x*x+y*y for x, y in port)
               for port in zip(*(r["outgoing"] for r in cases))]
        angle = radians(patch["angle_deg"])
        # Positive normal component points out of the front face.
        normal = cos(angle)*fsum([rear, -front, -out[0], out[1]])/299792458.
        tangent = sin(angle)*heat/299792458.
        forces.append([normal*n+tangent*t for n, t in zip(patch["normal"], patch["tangent"])])
        powers.append(heat)
        samples.append(dict(layer_W=layers, outgoing_W=out, normal_N=normal,
                            tangent_N=tangent, absolute_balance_sum_W=total*error))
    common = dict(frame="bench", source=source, points_m=[p["point_m"] for p in patches])
    return dict(heat=dict(common, power_W=powers, total_W=fsum(powers)),
                force=dict(common, forces_N=forces), samples=samples,
                target_normals=[p["normal"] for p in patches])
