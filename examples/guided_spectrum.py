"""Check passive thermal responses across calibration and held-out tones."""
import numpy as np
from os_photonics.guided_spectrum import thermal_spectrum
from guided_periodic_bridge import support, F0


def study():
    hz = [i*.5*F0 for i in range(13)]
    calibration, target = [1, 3, 6, 12], [2, 4, 8]
    a = 1e-4*np.sqrt(2j*np.pi*np.array(hz[1:])*1e4)
    for n in (0, 8, 16, 32):
        z = np.r_[100., 100.*np.tanh(a)/a] if not n else support(n, hz, True)["impedance_K_W"]
        assert abs(z[0]-100.) < 1e-9
        for segments in (64, 256):
            spec = dict(source="synthetic", dc_K_W=100., observed_Hz=np.array(hz)[calibration],
                        error_K_W=[.05]*4, target_Hz=np.array(hz)[target], scale_Hz=F0,
                        segments=segments)
            r = thermal_spectrum(**spec, observed_K_W=z[calibration])
            bad = thermal_spectrum(**spec, observed_K_W=z[[3, 1, 6, 12]])
            print(n, segments, r["status"], "swapped", bad["status"])
            assert bad["status"] == "incompatible"
            if "targets" not in r:
                continue
            for row, value in zip(r["targets"], z[target]):
                interval = np.array([row["real_K_W"], row["imag_K_W"]])
                width = np.diff(interval, axis=1).ravel()/abs(value)
                print(row["frequency_Hz"], value, width, max(width) <= .05)
                for reference in ([value.real, value.imag], row.get("witness_K_W", [value.real, value.imag])):
                    assert np.all(interval[:, 0] <= reference) and np.all(reference <= interval[:, 1])


if __name__ == "__main__":
    study()
