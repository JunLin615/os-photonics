"""Independent Poisson sum for accepted label errors."""
from flint import arb, ctx
from os_photonics.line_gate_dose import selective_order


def probabilities(mean):
    values = [(-mean).exp()]
    for k in range(1, 401):
        values.append(values[-1]*mean/k)
    return values, values[-1]*mean/(401-mean)


with ctx.workprec(224):
    a, b, risk = arb(120), arb(80), arb(".001")
    cutoff = next(k for k in range(401) if selective_order(a, b, k, risk))
    assert cutoff == 18
    x, tx = probabilities(a)
    y, ty = probabilities(b)
    right = wrong = arb(0)
    for j in range(cutoff, len(x)):
        right += x[j]*sum(y[:j-cutoff+1])
        wrong += y[j]*sum(x[:j-cutoff+1])
    assert 0 < wrong and (wrong+tx+ty)/(wrong+right) < risk
    assert not selective_order(a, a, 50, risk)
    assert not selective_order(a, b, 0, risk)
