"""Direct Green integration and independent absorption at admissible local temperatures."""
from flint import ctx, arb
import numpy as np
from os_photonics.guided_ramp_arb import _depth_floor, _lower
from os_photonics.guided_feedback import pump_jacobian
from os_photonics.guided_thermal_report import example


def run():
    n = 64
    p = np.arange(n)**2+1
    # For the normalized slab G(x,y)=110+7 min(x,y).
    direct = (110+7*np.minimum.outer(np.arange(n), np.arange(n)+.5)/n)@p-2
    actual = list(_depth_floor(list(map(arb, p.tolist())), arb(2), arb(110), arb(7)))
    assert all(a == float(b) for a, b in zip(actual, direct))
    pump = example("weighted")["pump"]
    local = [arb(15)+arb(i)/16 for i in range(n)]
    source = _lower(arb(15), n, refine=True, coupled=True, local=local)
    plain = _lower(arb(15), n, refine=True, coupled=True)
    assert all(s > q for s, q in zip(source[1:], plain[1:]))
    for profile in (np.arange(n)%2, np.linspace(0., 1., n), np.zeros(n), np.ones(n)):
        low = np.array(list(map(float, local)))
        temperature = 300.+low+profile*(20.-low)
        fractions = pump_jacobian(**pump, temperature_K=temperature[::-1])[0]
        assert min(fractions-np.array(list(map(float, source)))[::-1]/n) > 0


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
