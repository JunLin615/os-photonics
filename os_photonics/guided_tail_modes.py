"""Check a fixed ten-mode heat envelope with ball arithmetic."""
from functools import lru_cache


WEIGHTS = (76029460, 9405243, 4752700, 2488834, 2255857, 1505855,
           1256804, 1200658, 488615, 962121)


@lru_cache(maxsize=4)
def verified(bits):
    """Verify the complete support and film once at each requested precision."""
    from flint import arb, ctx
    if bits != ctx.prec:
        raise ValueError("pass current Arb precision")
    rf = arb('101e-9')/(arb('1.5')*arb('1e-8'))
    cf = arb('101e-9')*arb('1e-8')*1700000
    entries = []
    minimum = arb(0)
    support = [arb(0)]*4096
    for j, weight in enumerate(WEIGHTS):
        a = arb(weight)/10**8
        v = (2*j+1)*arb.pi()/2*(1 if j%2 else arb('.997'))
        rate = v*v/arb('1e-4')
        u = (rate*rf*cf).sqrt()
        flux = u*u.sin()/rf
        top = u.cos()-10*flux
        if not (a >= 0 and u > 0 and u < arb.pi()/2
                and top*v.cos()-flux*100*v.sin()/v > 0):
            raise ArithmeticError("mode not verified")
        minimum += a*u.cos()
        entries.append((rate, a))
        for k in range(4096):
            angle = v*arb(2*k+1, 1)/8192
            support[k] += a*(top*angle.cos()-flux*100*angle.sin()/v)
    if not (minimum >= 1 and all(y >= (1-arb(k)/4096)*100/110 for k, y in enumerate(support))):
        raise ArithmeticError("initial comparison not verified")
    return tuple(entries)


def tail(elapsed):
    """Bound on the film divided by the front DC rise."""
    from flint import ctx
    return sum(a*(-rate*elapsed).exp() for rate, a in verified(ctx.prec))
