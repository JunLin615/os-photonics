"""Check periodic depth-moment feedback against optical and thermal subdivision."""
import numpy as np
from guided_smooth import setup
from os_photonics.guided_cap import cap_response, tanhc
from os_photonics.guided_periodic import _stack
from os_photonics.guided_moment_cycle import moment_cycle


def reference(spec, factor, reciprocal=False, profiles=False):
    m = np.arange(1025)
    edges = spec["edges"]
    columns = np.sinc(np.outer(m, np.diff(edges))/2)*np.cos(np.outer(m, (edges[:-1]+edges[1:])*np.pi/2))
    drive = (1.+(m != 0))[:, None]*columns
    count = 8*factor
    lateral = (np.pi*m/1e-4)**2
    kernel = np.empty((13, 9, count, len(m)), complex)
    for j in range(13):
        omega = 2*np.pi*spec["frequency_Hz"]*j
        a = 1e-4*np.sqrt(lateral+1j*omega*1e6/100.)
        if reciprocal:
            base = dict(**spec["thermal"]["cap"], support_argument=a, support_resistance=1e-6,
                        omega=omega, lateral_per_m2=lateral, slices=count)
            for i, unit in enumerate(np.eye(8)):
                r = cap_response(**base, source_fractions=unit.tolist())
                kernel[j, i] = np.array(list(r["slices_m2K_W"]))/1e-8
            r = cap_response(**base, source_depth_m=base["thickness_m"])
            kernel[j, 8] = np.array(list(r["slices_m2K_W"]))/(base["contact_m2K_W"]+1e-6*tanhc(a))
            continue
        for i, unit in enumerate(np.eye(count)):
            r = cap_response(**spec["thermal"]["cap"], support_argument=a, support_resistance=1e-6,
                             omega=omega, lateral_per_m2=lateral, slices=8, source_fractions=unit.tolist())
            kernel[j, :8, i] = np.array(list(r["slices_m2K_W"]))/1e-8
            kernel[j, 8, i] = r["flux_ratio"]
    pump = spec["pump"]
    light = spec["incident_W"]+spec["peak_W"]*np.cos(np.arange(64)[:, None]*2*np.pi/64)
    phase = 2*np.pi*pump["thickness_nm"]/(count*pump["wavelength_nm"])
    t = np.full((64, 16, 8), 300.)
    for _ in range(200):
        n = complex(*pump["n"])+complex(pump["dn_dK"], pump["dk_dK"])*(t-300.)
        _, loss = _stack(np.repeat(n.reshape(-1, 8), factor, axis=1), pump["substrate_n"], phase)
        q = np.fft.rfft(light[:, :, None]*loss.reshape(64, 16, count), axis=0, norm="forward")[:13]
        result = np.einsum("fijm,fmj->fim", kernel, drive @ q)
        new = 300.+np.fft.irfft(result[:, :8] @ columns, n=64, axis=0, norm="forward").transpose(0, 2, 1)
        assert 300. <= new.min() <= new.max() <= 320.
        if abs(new-t).max() <= 1e-10:
            if profiles:
                return dict(cosine_K=result[:, :8], support_W=result[:, 8])
            return new, result[:, 8]
        t = new
    raise RuntimeError("unresolved subcell feedback")


def model(spec, degree):
    v = moment_cycle(**spec, degree=degree, modes=1024, steps=200, tolerance_K=1e-10, phases=64, order=12)
    if v["status"] != "computed":
        raise RuntimeError(v)
    return v


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--reciprocal", action="store_true")
    opts = parser.parse_args()
    for ratio in (.1, .5):
        spec = setup(ratio, 16, 3)
        if opts.reciprocal:
            direct = reference(spec, 8)
            adjoint = reference(spec, 8, True)
            print("reciprocal errors", [abs(v-u).max() for v, u in zip(direct, adjoint)], flush=True)
            coarse = reference(spec, 16, True)
            ref = reference(spec, 32, True)
        else:
            coarse = reference(spec, 4)
            ref = reference(spec, 8)
        def delta(other):
            return np.array([abs(x-y).max() for x, y in zip(other, ref)])
        target = np.array([1e-5, 1e-9])
        good = delta(coarse) <= target/2
        print(ratio, "resolution", delta(coarse), good, flush=True)
        for degree in (None, 2, 4, 8):
            out = model(spec, degree)
            temp = 300.+np.fft.irfft(out["temperature_rise_K"], n=64, axis=0, norm="forward")
            diff = delta((temp, out["support_W"]))
            print(ratio, degree, diff, good & (diff <= target), flush=True)
