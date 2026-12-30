"""Phase-aware upper heat source bound for steady illumination of 13AC."""
from fractions import Fraction

from .guided_optical_phase import _Slab, index_box, intensity, thickness_factor
from .guided_pulse_steady import envelope
from .guided_ramp_arb import _edges, _envelope, _kernel


def _upper(floor, n, depth):
    from flint import acb, arb
    b = 2*arb.pi()*101/532*depth
    slope = acb("-.003", ".004")
    index = acb("2.1", ".08")+slope*((floor+20)/2)
    _, _, offset = index_box((100, 100))
    delta = abs(slope)*((20-floor)/2)+abs(offset).upper()
    wave, rear = b*index, arb("1.52")
    det = (wave*wave.sin()+acb(0, 1)*b*(rear+1)*wave.cos()
           +b*rear*wave.sin()/index)
    left, right = (_envelope(index, wave, p) for p in (1, rear))
    factor = b*b*delta*(2*abs(index)+delta)/abs(det)
    norm = left*right*factor
    if not norm < 1:
        raise ArithmeticError("unresolved optical inverse")
    low, high = zip(*_edges(index, wave, rear, n, right))
    other = [a for _, a in _edges(index, wave, 1, n, left)][::-1]
    error = [(right*norm/(1-norm)).upper()]*n
    for _ in range(4):
        response = _kernel(other, high, [x+e for x, e in zip(high, error)])
        error = [e.min(factor*y/n).upper() for e, y in zip(error, response)]
    second = [(factor*z/n).upper() for z in _kernel(other, high, error)]
    values = intensity(b, index, wave, rear, det, slope, floor,
                       [floor]*n, low, high, second, offset, error=error)
    # The product of the upper real and imaginary indices increases to 320 K.
    loss = 2*arb("2.0401")*arb(".1601")
    return [(b*loss*(2*b/abs(det))**2*x).upper() for x in values]


def compare(*, peak_mW, pieces, segments=64, bits=96, steps=24):
    """Check the steady upper temperature on all actual thickness pieces."""
    from flint import arb, ctx
    if type(pieces) is not int or pieces <= 0:
        raise ValueError("require positive integer pieces")
    prior = envelope(peak_mW=peak_mW, segments=segments, bits=bits, steps=steps)
    if "floor_mK" not in prior:
        return dict(status=prior["status"], original=prior)
    with ctx.workprec(bits):
        floor = arb(prior["floor_mK"])/1000
        limits = []
        for i in range(pieces):
            a = Fraction(10000*i, pieces)-5000
            depth = thickness_factor(_Slab(a, a+Fraction(10000, pieces)))
            try:
                cells = _upper(floor, segments, depth)
            except ArithmeticError:
                return dict(status="unresolved_optical", original=prior)
            resistance = 101*depth/15
            total = sum((110+resistance*j/segments)*x for j, x in enumerate(cells, 1))
            limits.append((peak_mW*total/(995*segments)).upper())
        bound = min(arb(prior["rise_K"]).upper(), max(limits))
        unique = bound < 20 and arb(prior["ratio"]) < 1
        return dict(status="unique_steady" if unique else "unresolved", original=prior,
                    rise_K=str(bound), pieces_K=list(map(str, limits)))
