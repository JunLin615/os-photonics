"""Fixed-geometry polarization response of a finite coherent receiver."""
from copy import deepcopy
from math import cos, sin, hypot, isfinite, sqrt
from . import solve


def _pair(z):
    return [z.real, z.imag]


def _dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def _electric(basis, x, y):
    return [_pair(x*u + y*v) for u, v in zip(*basis)]


def _power(H, x, y):
    return H[0]*abs(x)**2 + H[1]*abs(y)**2 + 2*(x.conjugate()*complex(*H[2])*y).real


def _response(packet, x, y):
    mode = sum(complex(*z)*a for z, a in zip(packet["mode_row_sqrt_W"], (x, y)))
    return (_power(packet["collected_W"], x, y), _power(packet["selected_W"], x, y), mode)


def _minimum(H):
    a, b, z = H
    return (a+b-hypot(a-b, 2*abs(complex(*z))))/2


def _difference(A, B):
    return [A[0]-B[0], A[1]-B[1], _pair(complex(*A[2])-complex(*B[2]))]


def _audit(packet):
    if packet["kind"] != "cubepolar" or len(packet["mode_row_sqrt_W"]) != 2:
        raise ValueError("expected cubepolar response")
    a, b = (complex(*z) for z in packet["mode_row_sqrt_W"])
    mode = [abs(a)**2, abs(b)**2, _pair(a.conjugate()*b)]
    C, S = packet["collected_W"], packet["selected_W"]
    floors = [_minimum(_difference(C, S)), _minimum(_difference(S, mode))]
    if not all(isfinite(v) for v in [*floors, *C[:2]]) or min(floors) < -1e-10*max(C[:2]):
        raise ValueError("inconsistent aperture, analyzer and mode powers")
    return floors


def build(request, input_x, source):
    """Generate a JSON-compatible response and one independent holdout."""
    case = deepcopy(request)
    dev = case["device"]
    k = dev.get("direction", [0, 0, 1])
    if case.get("task") != "cubereceiver" or "polarization" in dev or case.get("mode_goal"):
        raise ValueError("provide a cubereceiver without preset polarization or mode_goal")
    if not isinstance(source, str) or not source.strip():
        raise ValueError("source provenance required")
    if (len(input_x) != 3 or len(k) != 3 or not all(map(isfinite, input_x))
            or abs(_dot(input_x, input_x)-1) > 1e-12 or abs(_dot(input_x, k)) > 1e-12):
        raise ValueError("expected transverse real unit input_x")
    y = [k[i-2]*input_x[i-1]-k[i-1]*input_x[i-2] for i in range(3)]
    basis = [list(input_x), y]
    h = sqrt(.5)
    probes = [(1, 0), (0, 1), (h, h), (h, h*1j), (.6, -.48-.64j)]
    results = [item["result"] for item in solve([
        dict(case, device=dict(dev, polarization=_electric(basis, x, y0))) for x, y0 in probes])]
    if any(r["status"] != "computed" for r in results):
        return dict(status="unresolved", request=case, source=source, probes=results)

    def matrix(key):
        a, b, p, q = [r[key] for r in results[:4]]
        mean = (a+b)/2
        return [a, b, [p-mean, mean-q]]

    packet = dict(kind="cubepolar", request=case, source=source, input_basis=basis,
                  collected_W=matrix("collected_W"), selected_W=matrix("selected_W"),
                  mode_row_sqrt_W=[r["mode_sqrt_W"] for r in results[:2]],
                  probe_diagnostics=[r["diagnostics"] for r in results])
    packet["minimum_slack_W"] = _audit(packet)
    C, S, m = _response(packet, *probes[-1])
    actual = results[-1]
    errors = [C-actual["collected_W"], S-actual["selected_W"], abs(m-complex(*actual["mode_sqrt_W"]))]
    scale = max(packet["collected_W"][:2])
    packet["holdout"] = dict(jones=list(map(_pair, probes[-1])), collected_error_W=errors[0],
                             selected_error_W=errors[1], mode_error_sqrt_W=errors[2])
    packet["status"] = ("computed" if max(abs(errors[0]), abs(errors[1])) <=
                        1e-9*scale and errors[2] <= 1e-9*sqrt(scale) else "unresolved")
    return packet


def replay(packet, ensemble):
    """Average an explicit sequence of (probability, complex x, complex y)."""
    if packet.get("status") != "computed":
        raise ValueError("unresolved response")
    _audit(packet)
    case = packet["request"]
    R = case.get("reference_W", 0.)
    theta = case.get("reference_phase_rad", 0.)
    if not isfinite(R) or R < 0 or not isfinite(theta):
        raise ValueError("invalid reference")
    mass = C = S = P = 0.
    M = 0j
    for p, x, y in ensemble:
        x, y = complex(x), complex(y)
        n = abs(x)**2+abs(y)**2
        if not isfinite(p) or p < 0 or not isfinite(n) or abs(n-1) > 1e-12:
            raise ValueError("require nonnegative weights and unit Jones vectors")
        c, s, m = _response(packet, x, y)
        mass += p
        C += p*c
        S += p*s
        P += p*abs(m)**2
        M += p*m
    if abs(mass-1) > 1e-12:
        raise ValueError("ensemble probabilities must sum to one")
    beat = 2*sqrt(R)*(M*complex(cos(theta), -sin(theta))).real
    return dict(collected_W=C, selected_W=S, mode_W=P, mean_mode_sqrt_W=_pair(M),
                beat_W=beat, plus_W=(S+R+beat)/2, minus_W=(S+R-beat)/2)
