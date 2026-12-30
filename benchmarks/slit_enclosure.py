"""Ball arithmetic replay of frozen #903 complex-gain witnesses."""
import json
from decimal import Decimal, localcontext
from pathlib import Path

from flint import arb, ctx
from os_photonics.radial_enclosure import enclose, slit


def readings(wave, x, truth, joint):
    r, n, k, g, h, t = x
    D = Decimal
    gradient = D(".001") if truth else D(0)
    radius = D("142.08")+D(".02")*r
    mean = D("1.5")+D(".0001")*n
    loss = D(".01")+D(".0001")*k
    gain = (1+D(".001")*g, D(".001")*h)
    if abs(g)**2+abs(h)**2 > 1 or max(map(abs, x)) > 1:
        raise ValueError("outside registered budget")
    values = []
    for sign, angles in [(1, [90, 45, 135]), (-1, [45, 135])]:
        out = enclose(radius_nm=str(radius), wavelength_nm=wave,
                      core=(str(mean-17*gradient/32), str(loss)),
                      edge=(str(mean+15*gradient/32), str(loss)),
                      counter=(0, sign), irradiance_W_m2=1000,
                      order=10, steps=20, degree=64, bits=224)
        if sign == 1:
            force = out["force_N"]
        rows = slit(out, angles_deg=angles, half_deg=".5", offset_deg=str(D(".1")*t),
                    gain=tuple(map(str, gain)))
        values.extend(value for row in rows for value in row)
        if not joint:
            break
    return values, force


def report(wave, x, joint):
    target, ref = readings(wave, [Decimal(0)]*6, True, joint)
    data, candidate = readings(wave, x, False, joint)
    errors = [abs(a-b) for a, b in zip(data, target)]
    limit = arb(".0001")
    passed = sum(e <= limit for e in errors)
    failed = sum(e > limit for e in errors)
    print(wave, "passed / failed / unresolved", passed, failed, len(data)-passed-failed)
    print("amplitude residuals", errors)
    delta = abs(candidate-ref)
    print("force error N", delta, "pass", delta <= arb("3e-22"), "fail", delta > arb("3e-22"))


if __name__ == "__main__":
    with localcontext() as precision, ctx.workprec(224):
        precision.prec = 60
        for a, b in [(".9994922024716023", "-.00027067566590241937"),
                     (".9995031942712543", "-.0002799874830461155")]:
            report(532, [1, 0, 0, (Decimal(a)-1)*1000, Decimal(b)*1000, Decimal("-.025")], False)
        path = Path(__file__).with_name("radial_prediction.json")
        frozen = json.loads(path.read_text(), parse_float=Decimal)
        for wave in (532, 488):
            report(wave, frozen, True)
