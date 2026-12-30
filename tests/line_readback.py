"""The three-digit printed radius can cross a signed decision threshold."""
from flint import arb, ctx
from os_photonics.line_readback import render_force

for bits in (96, 224, 512):
    with ctx.workprec(bits):
        floor = arb("1e-28")
        positive = arb("1.49720977651716544667e-24", "1.4969e-24")
        assert positive > floor and not arb(positive.str(more=True)) > floor
        near = arb("1.49720977651716544667e-24", "1.4972e-24")
        values = [positive, -positive, near, -near, arb(0), floor, -floor]
        for full in (False, True):
            texts, signs = render_force(values, floor, full)
            assert signs == [1, -1, 0, 0, 0, 0, 0]
            for raw, value, sign in zip(texts, values, signs):
                parsed = arb(raw)
                assert parsed.contains(value)
                assert sign == (1 if parsed > floor else -1 if parsed < -floor else 0)
