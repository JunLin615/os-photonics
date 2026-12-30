"""Check spectral replicas and compare with the period-map eigenvalues."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_floquet import depth_floquet
from os_photonics.guided_floquet import floquet
from os_photonics.guided_mode_count import count_modes


def compare(power, ratio, fraction, multiplier, segments=16):
    data = example()
    hz = float(ratio*np.sqrt(1000)/4e-4)
    shared = dict(pump=data["pump"], bath_K=data["bath_K"], incident_W=power,
                  peak_W=power*fraction, frequency_Hz=hz, tolerance_K=1e-10, multiplier=multiplier)
    result = floquet(**shared, thermal=dict(data["thermal"], count=8), support_cells=64,
                     steps=64, phases=48, order=12, iterations=200)
    if result["status"] != "computed":
        raise ArithmeticError(result["status"])
    low, high = (-50000., 50000.)
    if power == .2 and multiplier == 40.:
        low, high = .7*3585813., 1.3*3585813.
    eigen = np.linalg.eigvals(result["monodromy"])
    rates = hz*np.log(eigen[eigen != 0].astype(complex))
    real = rates[(low < rates.real) & (rates.real < high)]
    print("W ratio fraction multiplier", power, ratio, fraction, multiplier,
          "base strip rates", real, flush=True)
    for count in (3, 5):
        row = depth_floquet(**shared, thermal=data["thermal"], steps=200, order=8,
                            phases=32, degree=12, sidebands=count)
        if row["status"] != "computed":
            print(row["status"])
            continue
        for width in (.5, 1.5):
            span = float(width*2*np.pi*hz)
            replicas = real[:, None].imag+2*np.pi*hz*np.arange(-2, 3)
            expected = np.count_nonzero(abs(replicas) < span)
            if np.any(abs(replicas) == span):
                expected = None
            report = count_modes(row["matrix"], real_range=(low, high), imaginary_range=(-span, span),
                                 segments=segments, phase_limit=float(np.pi/2))
            print(count, width, expected, report, report["status"] == "sampled"
                  and expected == report["fine"]["winding"])


if __name__ == "__main__":
    import sys
    segments = 128 if sys.argv[1:] == ["--fine"] else 16
    for power in (.04, .2):
        for ratio in (.1, .5, 1.75):
            compare(power, ratio, .6, 1., segments)
        compare(power, .5, .6, 40., segments)
    compare(.12, .3, .4, 1., segments)
    for scale in (.98, .99, .995):
        compare(.2, .5, .6, scale*6.77441611, segments)
