"""Identify two amplitude multipliers on fixed spatial profiles."""
import numpy as np
from os_photonics.guided_coating import guided_coating
from os_photonics.guided_inverse import separate_sidebands
from guided_coating import build, RATIOS


TRUTH = np.array([.87*np.exp(.21j), 1.08*np.exp(-.17j)])
SETS = ((0,), (0, 1), (0, 2), (0, 1, 2, 3))


def observations(data, wavelength, count):
    k = 2*np.pi*1e9/wavelength
    drive = np.exp(2j*np.pi*np.arange(count)/count)
    temperature = data["temperature_K"][:, None]+np.outer(data["temperature_peak_K"]*TRUTH[1], drive).real
    assert temperature.min() >= 290 and temperature.max() <= 310
    temp = temperature-300
    motion = data["opd_m"][:, None]+np.outer(data["opd_peak_m"]*TRUTH[0], drive).real
    n, d = 1.9+.00015*temp, 101e-9*(1+.00002*temp)
    a = (1-n)/(1+n)
    b = (n-1.52)/(n+1.52)*np.exp(2j*k*n*d)
    field = (a+b)/(1+a*b)*np.exp(1j*k*(motion-2*(d-101e-9)))
    return np.fft.fft(data["weights"] @ field)[[1, -1]]/count


def frames(ratio):
    base, refined = build(ratio, 16, 256, 128, 256), build(ratio, 24, 384, 256, 512)
    rows = []
    for wavelength in (633., 532.):
        prediction = guided_coating(**dict(base, wavelength_nm=wavelength))
        measured = observations(refined, wavelength, 128)
        assert max(abs(measured-observations(refined, wavelength, 256))) <= 1e-12
        for sign, y in zip(("positive", "negative"), measured):
            coeff = prediction[sign]
            vector = np.array([coeff["support"], coeff["coating"]])
            error = .005*abs(vector)+2e-9
            expected = vector @ (TRUTH if sign == "positive" else TRUTH.conj())
            assert abs(expected-y) <= error @ abs(TRUTH)
            noise = 7e-8*np.exp(1j*(1+len(rows)))
            rows.append(dict(sign=sign, observed=complex(y+noise), observed_error=1e-7,
                             support=complex(vector[0]), support_error=float(error[0]),
                             coating=complex(vector[1]), coating_error=float(error[1])))
    return rows


def check():
    counts = np.zeros((len(SETS), 2), int)
    for ratio in RATIOS:
        rows = frames(ratio)
        for i, ids in enumerate(SETS):
            result = separate_sidebands(source="synthetic Airy", rows=[rows[j] for j in ids])
            print(ratio, ids, result)
            if result["status"] == "bounded":
                assert (abs(TRUTH-result["center"]) <= result["radius"]).all()
                counts[i] += [1, max(result["radius"]) <= .05]
    return counts


if __name__ == "__main__":
    print("counts", check())
