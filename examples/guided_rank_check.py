"""Independent mass normalization and rank checks on a small guided mesh."""
import numpy as np
from os_physics import solve
from os_photonics.guided_adjoint import guided_modulation
from guided_transverse import build, PEAK, RHO, FORCE, integrate


def check():
    data, pump, _ = build(4, 4)
    solid = data["structure"]
    reference = solve(dict(solid, kind="solid_modes", modes=6,
                           materials=[dict(m, rho_kg_m3=RHO) for m in solid["materials"]]))
    freq = reference["frequency_Hz"]
    assert abs(freq[1]/freq[2]-1) < 1e-10
    for rank in (0, True, 2, 3, 125):
        try:
            guided_modulation(**data, mode_rank=rank, frequencies_Hz=[PEAK])
        except ValueError:
            pass
        else:
            raise AssertionError("invalid or repeated rank accepted")
    for rank in (1, 4):
        result = guided_modulation(**data, mode_rank=rank, frequencies_Hz=[PEAK])
        row = result["rows"][0]["mode"]
        assert abs(row["natural_Hz"]/freq[rank-1]-1) < 1e-9
        shape = np.array(reference["mode_shapes"][rank-1])[data["observe"], 2]
        sign = np.sign(shape @ row["front_shape_per_sqrt_kg"])
        assert np.linalg.norm(shape*sign-row["front_shape_per_sqrt_kg"]) < 1e-8*np.linalg.norm(shape)
        probe = 2*(shape @ data["opd_weights"])
        assert abs(probe*sign-row["readout_per_sqrt_kg"]) < 1e-9*np.linalg.norm(shape)
        if rank == 4:
            numerator = integrate(row, pump)[1]*complex(*row["denominator_per_s2"])
            assert abs(numerator/(FORCE*(shape @ pump)*probe)-1) < 1e-9
        else:
            legacy = guided_modulation(**data, first_mode=True, frequencies_Hz=[PEAK])
            assert abs(legacy["rows"][0]["first_mode"]["natural_Hz"]/row["natural_Hz"]-1) < 1e-10
        print(rank, row["natural_Hz"], freq[rank-1])


if __name__ == "__main__":
    check()
