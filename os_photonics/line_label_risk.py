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
