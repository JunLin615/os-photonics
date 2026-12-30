"""Probe signs and normalization against exact homogeneous optical fields."""
from flint import acb, arb, ctx
from os_photonics.guided_ramp_arb import _lower


def run():
    b = 2*arb.pi()*101/532
    for n in (8, 64):
        for low in (0, 10, 18, 20):
            settings = dict(refine=True, coupled=True, local=[arb(low)]*n)
            earlier = _lower(arb(low), n, **settings)
            result = _lower(arb(low), n, phase=True, **settings)
            assert all(a >= b for a, b in zip(result, earlier))
            if n == 64 and low != 20:
                assert sum(result) > sum(earlier)
            for temperature in (low, 20):
                index = acb("2.1", ".08")+acb("-.003", ".004")*temperature
                rear = arb("1.52")
                phase = index*b
                reflection = (index-rear)/(index+rear)
                bounce = (index-1)/(index+1)*reflection*(acb(0, 2)*phase).exp()
                forward = 2/(1+index)/(1-bounce)
                for j, bound in enumerate(result):
                    for point in (2*j, 2*j+1, 2*j+2):
                        z = arb(point)/(2*n)
                        field = forward*((acb(0, 1)*phase*(1-z)).exp()
                                         +reflection*(acb(0, 1)*phase*(1+z)).exp())
                        assert bound < b*(index**2).imag*abs(field)**2


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
