"""Compare the sign diagnostic to a separate user-specified force floor."""
import json
import sys


def _compare(*, frame, basis, bits, limits, nominal_counts, mixing, bias, spectra, independent_poisson=False,
             kernel_challenge=None):
    from fractions import Fraction
    from flint import ctx
    from .line_witness import certify
    from .line_likelihood import paired_test
    from .radial_enclosure import _real
    from .split_exposure import fit, shared

    if (len(spectra) != 2 or "cubic" not in frame or frame.get("sides") is not None
            or frame.get("extra_phase_rad") is not None or not limits.get("third")
            or frame.get("bias_range") is None or frame.get("mixing_range") is None):
        raise ValueError("require two spectra and three signed-broadening monitor channels")
    for value, key in ((mixing, "mixing_range"), (bias, "bias_range")):
        low, high = map(Fraction, frame[key])
        if not low <= Fraction(value) <= high:
            raise ValueError("candidate outside calibrated kernel")
    results, fractions = [], []
    with ctx.workprec(bits):
        floor = _real(frame["floor_N"])
        for spectrum in spectra:
            atoms = list(map(Fraction, spectrum["positions"]))
            p = list(map(Fraction, spectrum["masses"]))
            if not atoms or len(atoms) != len(p) or min(p) <= 0 or max(map(abs, atoms)) > 1:
                raise ValueError("require positive relative masses on the monitored support")
            m, v, w = [sum(a*x**j for a, x in zip(p, atoms))/sum(p) for j in (1, 2, 3)]
            fractions.append([(1+m)/2, v, (1+w)/2])
            exposure = fit(channels=[frame[k] for k in ("linear", "quadratic", "cubic")],
                           red_fractions=fractions[-1], alpha=frame["alpha"],
                           nominal_range=[nominal_counts]*2)
            if exposure["status"] != "compatible":
                results.append(dict(status="incompatible"))
                continue
            check = certify(basis=basis, limits=limits, mixing=mixing, bias=bias,
                            positions=list(map(str, atoms)), masses=spectrum["masses"], bits=bits)
            if check["status"] != "inside":
                results.append(dict(status="unresolved", reason="moment check"))
                continue
            values = check["force_N"]
            signs = [1 if x > floor else -1 if x < -floor else 0 for x in values]
            results.append(dict(status="compatible", exposure=exposure, signs=signs,
                                force_N=[x.str(more=True) for x in values]))
    flipped = []
    if all(r["status"] == "compatible" for r in results):
        flipped = [i for i, (a, b) in enumerate(zip(results[0]["signs"], results[1]["signs"]))
                   if a*b == -1]
    calibration = shared(channels=[frame[k] for k in ("linear", "quadratic", "cubic")],
                         red_pairs=list(zip(*fractions)), alpha=frame["alpha"],
                         nominal_counts=nominal_counts)
    likelihood = None
    if type(independent_poisson) is not bool:
        raise ValueError("require an explicit Boolean independence declaration")
    if independent_poisson and calibration["status"] == "compatible":
        likelihood = paired_test(channels=[frame[k] for k in ("linear", "quadratic", "cubic")],
                                 paired=calibration, risk=frame["alpha"], repetitions=[1, 2, 4, 16])
    report = dict(status="reversal" if flipped else "not_demonstrated", shared_calibration=calibration,
                  fixed_pair_likelihood=likelihood, reversed_profiles=flipped, candidates=results)
    if kernel_challenge is not None:
        if not isinstance(kernel_challenge, dict) or set(kernel_challenge) not in (
                {"bias_range", "mixing_range"}, {"bias_range", "mixing_range", "slope", "width_range"},
                {"bias_range", "mixing_range", "slope", "width_range", "phase_radius_rad"}):
            raise ValueError("require separate challenge bounds for both mixing and bias")
        if "phase_radius_rad" in kernel_challenge:
            _real(kernel_challenge["phase_radius_rad"])
        if "slope" in kernel_challenge:
            widths = kernel_challenge["width_range"]
            if (not isinstance(widths, (tuple, list)) or len(widths) != 2
                    or any(type(x) not in (int, str) for x in [*widths, kernel_challenge["slope"]])
                    or not 0 <= Fraction(widths[0]) <= Fraction(widths[1])
                    or Fraction(kernel_challenge["slope"]) < 0):
                raise ValueError("require exact nonnegative slope and ordered width endpoints")
        if calibration["status"] == "compatible" and all(r["status"] == "compatible" for r in results):
            from .line_kernel_box import challenge
            with ctx.workprec(bits):
                report["kernel_challenge"] = challenge(basis=basis, spectra=spectra, floor=floor,
                                                       **kernel_challenge)
        else:
            report["kernel_challenge"] = dict(status="unavailable")
    return report


def solve(*, model, setup, frame, instrument_floor_N, alternatives=None):
    """Replay a single acquisition. Return per-force magnitude classifications."""
    if model not in ("continuous", "discrete"):
        raise ValueError("require continuous or discrete spectral data")
    try:
        from flint import arb, ctx
    except ModuleNotFoundError as exc:
        if exc.name != "flint":
            raise
        return dict(status="missing_dependency", package="python-flint")
    from .radial_enclosure import _real
    if model == "continuous":
        from .line_monitor import solve as evaluate
    else:
        from .line_force import solve as evaluate
    with ctx.workprec(224):
        floor = _real(instrument_floor_N)
        if not floor > 0:
            raise ValueError("require a positive instrument floor in N")
        if alternatives is None:
            result, = evaluate(setup=setup, frames=[frame])
        else:
            if model != "continuous":
                raise ValueError("spectral witnesses require continuous mode")
            from .line_monitor import prepare, replay
            bits = setup["band"].get("bits", 224)
            challenge = alternatives.get("kernel_challenge")
            if isinstance(challenge, dict) and "phase_radius_rad" in challenge:
                setup = dict(setup, band=dict(setup["band"], quadrature=True))
            basis = prepare(**setup)
            result = replay(basis=basis, bits=bits, **frame)
        out = dict(status=result["status"], model=model, sign_test=result,
                   instrument_floor_N=instrument_floor_N, magnitude=[])
        if alternatives is not None:
            if result["status"] == "incompatible":
                out["alternatives"] = dict(status="incompatible")
            else:
                out["alternatives"] = _compare(frame=frame, basis=basis, bits=bits,
                                                limits=result["limits"], **alternatives)
        for raw in result.get("force_N", []):
            value = abs(arb(raw))
            out["magnitude"].append("below" if value < floor else
                                    "above" if value > floor else "unresolved")
        return out


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
