"""Two whole-record permutations with a known physical dose schedule."""
from fractions import Fraction as F
from flint import arb


def error_bounds(*, photons, arms, dark, tag_ppm, uncertainty_ppm=0):
    """Bound minimax forced-order risk for two gates with equal arm counts.

    Each balanced unit quadrature contributes four arms. The means sum
    to arms * photons * (1 ± tag) plus arms * dark in each gate. Use the
    same tag across all quadratures. Independent Poisson noise, known
    uniform dark mean, absolute tag error in ppm of nominal photons.
    """
    d, e = F(tag_ppm)/10**6, F(uncertainty_ppm)/10**6
    if (type(arms) is not int or arms <= 0 or arms % 4 or type(photons) is not int or photons <= 0
            or F(dark) < 0 or d < 0 or e < 0 or d+e > 1):
        raise ValueError("require positive balanced dose, valid dark mean and physical tag range")
    if d <= e:
        return arb(".5"), arb(".5")
    # Least separation of the two allowed exposures. Equal independent
    # dark addition is a common noisy channel on the ideal observations.
    contrast = arb(str(d-e))
    baseline = arb(arms*photons)
    change = baseline*contrast

    def exponent(background):
        mean = baseline+arms*arb(str(background))
        return (2*change/((mean+change).sqrt()+(mean-change).nonnegative_part().sqrt()))**2

    affinity = (-exponent(0)).exp()
    # TV <= sqrt(1-affinity^2); rationalize the lower bound near zero.
    lower = affinity**2/(2*(1+(1-affinity**2).nonnegative_part().sqrt()))
    # Compare totals, counting ties as errors. Random guessing also works.
    upper = (-exponent(dark)).exp().min(arb(".5"))
    return lower, upper


def poisson_order(high, low):
    """Enclose Pr(X<Y)+Pr(X=Y)/2 for independent Poisson means high>low>0.

    Tilt to equal means m. The remaining expectation of exp(-t |X-Y|)
    is a Poisson-kernel average of the symmetric Skellam characteristic
    function. On [0,h], replace 2(1-cos x) by x² and c*x² to sandwich
    the integrand. Extend both quadratics to infinity for the erfc integral.
    """
    if not high > low > 0:
        raise ValueError("require strictly ordered positive Arb means")
    m = (high*low).sqrt()
    gap = ((high-low)/(high.sqrt()+low.sqrt()))**2
    # gap = 4*m*sinh(t/2)^2, t = log(high/low)/2.
    scale = (1+gap/(4*m)).sqrt()/2
    h = (64/m).sqrt().min(arb(3))
    c = 1-h*h/12
    gaussian = scale*gap.sqrt().erfc()
    # Lower extension tail: bound the exponential at h and integrate
    # the rational factor alone. Upper tail: Poisson kernel has mass pi.
    lower = gaussian-scale*(-gap-m*h*h).exp()
    upper = gaussian/c.sqrt()+(-gap-c*m*h*h).exp()/2
    return lower.union(upper).intersection(arb(".25", ".25"))


def order_risk(*, photons, arms, dark, tag_ppm, uncertainty_ppm=0):
    """Full ideal-data lower bound and noisy-total sorting upper bound."""
    # Reuse validation and exact schedule overlap from the coarse study.
    coarse = error_bounds(photons=photons, arms=arms, dark=dark, tag_ppm=tag_ppm,
                          uncertainty_ppm=uncertainty_ppm)
    d = (F(tag_ppm)-F(uncertainty_ppm))/10**6
    if d <= 0 or d == 1:
        return coarse
    high, low = [arb(str(arms*photons*(1+sign*d))) for sign in (1, -1)]
    background = arms*arb(str(F(dark)))
    ideal = poisson_order(high, low)
    noisy = poisson_order(high+background, low+background)
    return ideal.lower().max(coarse[0].lower()), noisy.upper().min(coarse[1].upper())
