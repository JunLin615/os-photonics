"""Simple-hypothesis diagnostics for independent Poisson count pairs."""
from fractions import Fraction
from math import ceil, exp, expm1, fsum, isfinite, log, log1p, sqrt


def compare(*, means, counts, risk, repetitions):
    """Second versus first, with both mean vectors fixed for future exposures."""
    if (not means or len(counts) != len(means)
            or any(type(n) is not int or n < 0 for n in counts)
            or type(risk) not in (float, int) or not 0 < risk < 1
            or not repetitions or any(type(k) is not int or k <= 0 for k in repetitions)):
        raise ValueError("require paired means, counts, positive repetitions and risk in (0, 1)")
    distances, terms, impossible = [], [], set()
    for pair, n in zip(means, counts):
        if len(pair) != 2 or any(isinstance(x, bool) for x in pair):
            raise ValueError("require two nonnegative Poisson means")
        a, b = map(Fraction, pair)
        if min(a, b) < 0:
            raise ValueError("negative Poisson mean")
        if n:
            impossible.update(i for i, x in enumerate((a, b)) if not x)
        if a == b:
            continue
        delta = float(b-a)
        # Avoid cancellation between nearby square roots.
        distance = (delta/(sqrt(a)+sqrt(b)))**2/2
        if not (0 < distance < float("inf")):
            raise ArithmeticError("unrepresentable distance")
        distances.append(distance)
        terms.append(-delta)
        if n and a and b:
            ratio = log1p(float((b-a)/a)) if abs(b-a) < a/2 else log(b)-log(a)
            terms.append(n*ratio)
    if len(impossible) == 2:
        raise ValueError("neither model can generate these counts")
    llr = None if impossible else fsum(terms)
    if llr is not None and not isfinite(llr):
        raise ArithmeticError("unrepresentable log likelihood ratio")
    d = fsum(distances)
    budget = ceil(-log(risk)/d) if d else None
    results = []
    for k in repetitions:
        x = k*d
        # TV <= sqrt(1 - affinity**2). Rationalize the small difference.
        lower = exp(-2*x)/(2*(1+sqrt(-expm1(-2*x))))
        upper = exp(-x)
        status = ("sufficient" if upper <= risk else
                  "impossible" if lower > risk else "unresolved")
        results.append(dict(repetitions=k, status=status, worst_error_lower=lower,
                            lr_error_upper=upper))
    return dict(log_ratio=llr, impossible_indices=sorted(impossible),
                negative_log_affinity=d, sufficient_repetitions=budget, bounds=results)


def paired_test(*, channels, paired, risk, repetitions):
    """Use split_exposure.shared output with the matching original channels."""
    if paired["status"] != "compatible" or len(paired["channels"]) != len(channels):
        raise ValueError("require a matching compatible pair")
    counts, means = [], []
    for data, calibration in zip(channels, paired["channels"]):
        arms = calibration["arms"]
        if len(arms) != 2 or len(data["counts"]) != 2 or len(data["dark_counts"]) != 2:
            raise ValueError("require two complementary arms")
        for arm, count, blank in zip(arms, data["counts"], data["dark_counts"]):
            counts.extend((count, blank))
            means.extend((arm["light_means"], [arm["dark_mean"]]*2))
    return compare(means=means, counts=counts, risk=risk, repetitions=repetitions)
