"""Ball checks of a concrete uniform-sphere witness with calibration disks."""

from decimal import Decimal, Inexact, localcontext
from flint import acb, ctx
from .conditional_force import require_uniform_slit
from .radial_enclosure import _complex, _real, enclose, slit


def replay(
    *,
    study,
    counter,
    irradiance_W_m2,
    radius_nm,
    n,
    gains,
    offset_deg,
    differential_offsets_deg,
    amplitude_change,
    common_amplitude_error,
):
    """Evaluate a trial using the original study with integer or decimal-string data.

    The pointing offset is shared, gain is per group, and each channel
    can use independent extra pointing, relative gain and observation
    shifts. The latter two disks are eliminated exactly. No phase shift.
    """
    with ctx.workprec(224):
        s = study
        require_uniform_slit(s)
        rows = s["readings"]
        links = s["offset_links"]
        if not (
            rows
            and set(gains) == {r["group"] for r in rows} == set(links)
            and len(set(links.values())) == 1
            and s.get("gain_links") is None
            and len(rows) == len(differential_offsets_deg)
        ):
            raise ValueError("expected shared pointing and free gains with one drift per row")
        def number(x):
            _real(x)
            return Decimal(x)

        def disk(value, center, limit):
            a, b = map(number, value)
            c, d = map(number, center)
            return number(limit) >= 0 and (a-c)**2+(b-d)**2 <= number(limit)**2

        with localcontext() as prec:
            prec.prec = 100
            prec.traps[Inexact] = True
            if not (
                abs(number(amplitude_change)) <= number(common_amplitude_error) < 1
                and abs(number(radius_nm) - number(s["radius_nm"])) <= number(s["radius_error_nm"])
                and disk(n, s["n"], s["index_radius"])
                and all(disk(g, [1, 0], s["gain_error"]) for g in gains.values())
                and abs(number(offset_deg)) <= number(s["offset_limit_deg"])
                and all(abs(number(d)) <= number(s["differential_offset_deg"])
                        for d in differential_offsets_deg)
            ):
                raise ValueError("candidate outside prior")
        costs = [_real(s[k]) for k in ("error", "margin", "differential_gain", "observation_error")]
        error, margin, differential, observation = costs
        if not (all(t >= 0 for t in costs) and margin <= error):
            raise ValueError("invalid receiver budgets")

        # Scale the quadrature counter by exact decimal arithmetic.
        models = {}
        with localcontext() as prec:
            prec.prec = 100
            prec.traps[Inexact] = True
            for sign in (1, -1):
                ratio = str(sign * (1 + Decimal(amplitude_change)))
                models[sign] = enclose(
                    radius_nm=radius_nm,
                    wavelength_nm=s["wavelength_nm"],
                    core=n,
                    edge=n,
                    counter=(0, ratio),
                    irradiance_W_m2=irradiance_W_m2,
                    order=10,
                    steps=20,
                    degree=64,
                    bits=224,
                )

            def model(z):
                value = _complex(z)
                if value not in (acb(0, 1), acb(0, -1)):
                    raise ValueError("expected nominal quadrature")
                return models[1 if value.imag > 0 else -1]

            slack = []
            for row, drift in zip(rows, differential_offsets_deg):
                offset = str(Decimal(offset_deg) + Decimal(drift))
                pair = slit(
                    model(row["counter"]),
                    angles_deg=[row["angle_deg"]],
                    half_deg=s["slit_half_deg"],
                    offset_deg=offset,
                    gain=gains[row["group"]],
                )[0]
                prediction = pair[("S1", "S2").index(row["channel"])]
                delta = abs(prediction - _complex(row["observed"]))
                slack.append(error - margin + observation + differential * abs(prediction) - delta)
            return dict(
                force_N=model(counter)["force_N"],
                slack=slack,
                compatible=all(v >= 0 for v in slack),
                excluded=any(v < 0 for v in slack),
            )
