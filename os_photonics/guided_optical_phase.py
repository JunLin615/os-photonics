"""First complex Green correction to the continuous synthetic film intensity."""


def intensity(b, index, wave, rear, det, slope, rise, local, lower, upper, second):
    """Return lower bounds on |E det/(2ib)|² in rear-first cells."""
    from flint import acb, arb
    n = len(local)
    coef = -b*b/(det*n)
    left, right, change = [], [], []
    for j, t in enumerate(local):
        z = arb(2*j+1, 1)/(2*n)
        def value(d, p):
            return (wave*d).cos()-acb(0, 1)*p/index*(wave*d).sin()
        left.append(value(1-z, 1))
        right.append(value(z, rear))
        # n(T)^2-index^2, with a single real temperature interval.
        shift = ((t-rise)+(20-t)*arb(0, 1))/2
        change.append(coef*(2*index+slope*shift)*slope*shift)
    prefix = acb(0)
    earlier = []
    for v, d in zip(right, change):
        earlier.append(prefix)
        prefix += v*v*d
    suffix = arb(0)
    result = [None]*n
    for j in reversed(range(n)):
        l, v, d = left[j], right[j], change[j]
        # Earlier source cells contribute L_i R_j^2. Later ones
        # contribute R_i L_j R_j. Both orderings on the diagonal
        # are enclosed by L_cell R_cell^2 with interval arguments.
        prior = (v.conjugate()*l*(earlier[j]+v*(v*d))).real
        scale = 1+2*suffix
        base = lower[j]**2 if scale >= 0 else arb(lower[j]).union(upper[j])**2
        result[j] = (base*scale+2*prior-2*upper[j]*second[j]).max(0).lower()
        suffix += (l*v*d).real
    return result
