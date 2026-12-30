"""Exact two-bin elimination and ambiguous four-bin readout."""
import numpy as np
from os_photonics.guided_depth import depth_intervals


def check():
    # Re = p0 + 2p1, Im = p0 + g. The two channels intersect at [.4,.5].
    args = dict(source="two bins", observed=[1.55+1.4j], heat=[[1+1j, 2]], force=[[1j]],
                force_ranges=[[.95, 1.05]], upper=[1., 1.], error=[.05])
    r = depth_intervals(**args)
    np.testing.assert_allclose(r["outer_half"]["interval"], [.4, .5])
    np.testing.assert_allclose(r["depth"]["interval"], [.5, .55])
    for row in r["depth"]["witnesses"]:
        u, v = row["fractions"]
        g, = row["drives"]
        assert abs(u+2*v-1.55) <= .05+1e-12 and abs(u+g-1.4) <= .05+1e-12
    assert depth_intervals(**dict(args, observed=[1.55+2j]))["status"] == "incompatible"
    flat = depth_intervals(**dict(args, heat=[[1.55+.4j]*4], upper=[.3]*4))
    np.testing.assert_allclose(flat["outer_half"]["interval"], [.4, .6])
    for cap in ([.3, .3], [1., 1., 1.]):
        try:
            depth_intervals(**dict(args, upper=cap))
        except ValueError:
            pass
        else:
            raise AssertionError("invalid cap")


if __name__ == "__main__":
    check()
