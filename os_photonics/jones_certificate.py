"""Standard-library verification of one conditional PSD probe bound."""
from fractions import Fraction
from itertools import combinations


def _vector(components):
    if len(components) != 4:
        raise ValueError("expected four [real, imaginary] pairs")
    return [(Fraction(x), Fraction(y)) for x, y in components]


def verify(*, squared_norm, intervals, vector, cuts, lower):
    """Replay a support certificate conditional on a positive semidefinite response.

    No feasibility check is made. An insufficient certificate does not
    exclude a different proof of the same lower bound.
    """
    power = Fraction(squared_norm)
    pairs = [tuple(map(Fraction, row)) for row in intervals]
    if power <= 0 or len(pairs) != 16 or any(a > b for a, b in pairs):
        raise ValueError("expected positive power and sixteen ordered signal intervals")
    terms = [(Fraction(1), _vector(vector))]
    for cut in cuts:
        weight = Fraction(cut["weight"])
        if weight < 0:
            raise ValueError("a PSD cut must have nonnegative weight")
        terms.append((-weight, _vector(cut["direction"])))

    # First accumulate D = v v* - sum(t w w*), then minimize tr(H D).
    # The four diagonal readings determine the common pair baselines.
    diagonal = [sum(t*(v[i][0]**2+v[i][1]**2) for t, v in terms) for i in range(4)]
    entries = []
    for i, j in combinations(range(4), 2):
        real = imag = Fraction(0)
        for t, v in terms:
            a, b = v[i]
            c, d = v[j]
            real += t*(a*c+b*d)
            imag += t*(b*c-a*d)
        entries.append((i, j, real, imag))

    def trace(column):
        # Rebuild H for one unit coordinate in reading space.
        y = [Fraction(0)]*16
        y[column] = Fraction(1)
        total = sum(x*d for x, d in zip(y[:4], diagonal))
        for k, (i, j, real, imag) in enumerate(entries):
            mean = (y[i]+y[j])/2
            total += 2*((y[4+2*k]-mean)*real+(mean-y[5+2*k])*imag)
        return total

    raw = Fraction(0)
    for k, (a, b) in enumerate(pairs):
        coefficient = trace(k)
        raw += min(coefficient*a, coefficient*b)
    bound = max(Fraction(0), raw/power)
    return dict(status="verified" if bound >= Fraction(lower) else "insufficient",
                supported=str(bound), assumption="positive_semidefinite")
