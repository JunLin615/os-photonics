"""Check finite gate compatibility before reporting a synthetic film exit limit."""
import argparse
import json
import sys
from .guided_gate_fit import gate_fit
from .guided_ramp_arb import shutter


def example():
    """Four synthetic shutters on a constant source."""
    from .guided_thermal_report import example as thermal_example
    case = thermal_example("gate_floor")
    settings = {k: case[k] for k in ("gain", "offset_W", "slew_W_s", "rounds", "step_s", "readings")}
    settings.update(bits=96, segments=64, subdivisions=1)
    return dict(source=case["source"], settings=settings, split=1)


def assess(*, source, settings, split, radius_ppm=None, rounding=None, phase=False, index_micro=None,
           constant_fallback=False, affine_fallback=False, thickness_ppm=0, thickness_parts=1):
    """No exit claim unless one history has been independently rechecked."""
    if not isinstance(source, str) or not source.strip() or not isinstance(settings, dict):
        raise ValueError("provide provenance and gate settings")
    required = {"gain", "offset_W", "slew_W_s", "rounds", "step_s", "readings", "bits", "segments"}
    if not required <= set(settings) <= required | {"subdivisions", "signed"}:
        raise ValueError("supply gate settings for the fixed comparison film")
    report = dict(input=dict(source=source, settings=settings, split=split),
                  model="fixed synthetic 532 nm film, 300 K bath, normal vacuum illumination",
                  initial="film and support in [300,320] K at time zero",
                  scope="parsed gate inputs, no acquisition or material errors beyond supplied budgets",
                  physical_front_peak_K=None, limit_s=None)
    if type(affine_fallback) is not bool:
        raise ValueError("affine_fallback must be boolean")
    if affine_fallback:
        report["input"]["affine_fallback"] = True
    if type(constant_fallback) is not bool:
        raise ValueError("constant_fallback must be boolean")
    if constant_fallback:
        report["input"]["constant_fallback"] = True
    if type(phase) is not bool or (phase and radius_ppm is None):
        raise ValueError("optical phase correction requires an explicit thermal radius")
    if type(thickness_ppm) is not int or not 0 <= thickness_ppm < 10**6:
        raise ValueError("invalid thickness radius")
    if type(thickness_parts) is not int or thickness_parts < 1:
        raise ValueError("positive integer thickness_parts required")
    if thickness_parts > 1:
        if not thickness_ppm:
            raise ValueError("cannot split a zero thickness radius")
        report["input"]["thickness_parts"] = thickness_parts
    if thickness_ppm:
        if radius_ppm is None:
            raise ValueError("use an explicit thermal radius for physical thickness")
        report["input"]["thickness_ppm"] = thickness_ppm
        report["model"] = "synthetic 532 nm, nominal 101 nm film, 300 K bath, normal vacuum illumination"
    if index_micro is not None:
        if not phase:
            raise ValueError("index radii require optical phase correction")
        report["input"]["index_micro"] = index_micro
    if phase:
        report["input"]["phase"] = True
    if radius_ppm is not None:
        if type(radius_ppm) is not int or not 0 <= radius_ppm < 10**6:
            raise ValueError("invalid thermal factor radius")
        report["input"]["radius_ppm"] = radius_ppm
        report["thermal"] = "independent film/support conductivity and capacity, contact conductance"
    gate = {k: settings[k] for k in required-{"bits", "segments"}}
    if rounding is not None:
        from .guided_gate_rounding import expanded
        outer = expanded(gate, **rounding)
        report["input"]["rounding"] = rounding
        report["outer_error_W"] = [r[-1] for r in outer]
        if rounding.get("shift"):
            report["outer_readings"] = outer
        settings = dict(settings, readings=outer)
    try:
        fallback = dict(constant_fallback=constant_fallback, affine_fallback=affine_fallback)
        fit = gate_fit(**gate, split=split, **fallback)
        if rounding is not None and fit["status"] == "inconsistent":
            # Contradictory nominal gates may become compatible. Feasibility
            # of the relaxation alone never provides a physical witness.
            outer_fit = gate_fit(**dict(gate, readings=outer), split=split, **fallback)
            if outer_fit["status"] == "inconsistent":
                fit = outer_fit
            else:
                fit = dict(status="unresolved", nominal_conflict=fit["conflict"])
        report["compatibility"] = fit
        if fit["status"] == "inconsistent":
            return dict(report, status="inconsistent")
        if radius_ppm is None:
            result = shutter(**settings)
        else:
            from .guided_layer_band import layer_shutter
            result = layer_shutter(radius_ppm=radius_ppm, phase=phase,
                                   index_micro=index_micro, thickness_ppm=thickness_ppm,
                                   thickness_parts=thickness_parts, **settings)
    except ModuleNotFoundError as exc:
        if exc.name not in ("numpy", "scipy", "flint"):
            raise
        return dict(report, status="missing_dependency",
                    dependency="python-flint" if exc.name == "flint" else exc.name)
    report["conditional"] = result
    if result["status"] == "inconsistent":
        if fit["status"] == "witness":
            raise ArithmeticError("verified history conflicts with a necessary condition")
        return dict(report, status="inconsistent")
    if fit["status"] != "witness":
        return dict(report, status="unresolved_compatibility")
    return dict(report, status=result["status"], limit_s=result["limit_s"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    args = parser.parse_args()
    try:
        out = example() if args.example else assess(**json.load(sys.stdin))
        print(json.dumps(out, allow_nan=False))
    except (KeyError, TypeError, ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
