"""Fixed thermal-range synthetic probe frames with a common gate offset."""
import numpy as np
from guided_fringe import arm, F0
from os_photonics.guided_fringe import guided_fringe
from os_photonics.guided_gates import gate_means, clock_regions
from os_photonics.count_limits import solve


RATIOS = (.95, 1.70, 1.75, 2.21, 2.97, 3.03)
WINDOWS = [[i/8, (i+1)/8] for i in range(8)]
PORTS = ("dark", "rejected")
OFFSET = .006


def predict(ratio, order=256, size=16):
    arms = [arm(ratio*F0, order, size, i) for i in (0, 1)]
    for a in arms:
        a["static_m"] = .001*a["static_m"]
        a["modulation_m"] = .001*a["modulation_m"]
    result = guided_fringe(arm_a=arms[0], arm_b=arms[1], wavelength_nm=633,
                           bias_turns=0., sidebands=12, harmonics=24)
    means = {p: np.array(gate_means(fringe=result, windows=WINDOWS, port=p,
                                    offset=OFFSET)["fraction"]) for p in PORTS}
    t, w = np.polynomial.legendre.leggauss(64)
    times = ((t+1)/16+np.arange(8)[:, None]/8+OFFSET).ravel()
    def field(a):
        d = a["static_m"][:, None]+np.outer(a["modulation_m"], np.exp(2j*np.pi*times)).real
        return a["weights"] @ np.exp(2j*np.pi*d/633e-9)
    a, b = map(field, arms)
    for port, values in zip(PORTS, (abs(a-b)**2/4, 1-(abs(a)**2+abs(b)**2)/2)):
        assert max(abs(means[port]-values.reshape(8, -1) @ (w/2))) <= 1e-14
    return result, means


def frames(predictions):
    rng = np.random.Generator(np.random.PCG64(41140))
    for scale in (1e10, 1e12):
        for r in RATIOS:
            for port in PORTS:
                for i, fraction in enumerate(predictions[r][1][port]):
                    n, m, d, b = map(int, rng.poisson([scale*(fraction+4e-11)+3, 1e8+20, 12, 80]))
                    yield dict(id=f"{scale}/{r}/{port}/{i}", count=n, reference_count=m,
                               stable_background=True, unit_ratio=[.99*scale/1e8, 1.01*scale/1e8],
                               signal_dark=dict(count=d, duration_ratio=4),
                               reference_dark=dict(count=b, duration_ratio=4))


def study():
    spatial = {r: predict(r) for r in RATIOS}
    mean = {r: predict(r, size=0)[0] for r in RATIOS}
    resolved = {}
    for r in RATIOS:
        trials = [predict(r, order=128)[1], predict(r, size=24)[1]]
        changes = max(abs(t[p]-spatial[r][1][p]).max() for t in trials for p in PORTS)
        resolved[r] = changes <= 2e-13
        print(r, "largest control change", changes)
    data = list(frames(spatial))
    report = solve(source="fixed synthetic guided gates", kind="synthetic", frames=data,
                   alpha=.05, linear_poisson=True)
    fractions = {row["frame"]["id"]: row["fraction"] for row in report["rows"]}
    for scale in (1e10, 1e12):
        common = [[[-.01, .01]], [[-.01, .01]]]
        for r in RATIOS:
            channels = {}
            for p in PORTS:
                values = [fractions[f"{scale}/{r}/{p}/{i}"] for i in range(8)]
                channels[p] = dict(windows=WINDOWS, intervals=values, leakage=[0., 1e-10],
                                   absolute_error=2e-13)
            if not resolved[r] or any(None in ch["intervals"] for ch in channels.values()):
                print(scale, r, "unresolved")
                continue
            truth = clock_regions(fringe=spatial[r][0], channels=channels,
                                  offset_cycles=[OFFSET, OFFSET], subdivisions=1)
            limits = [clock_regions(fringe=mean[r], channels=group, offset_cycles=[-.01, .01],
                                    subdivisions=128) for group in ({"dark": channels["dark"]}, channels)]
            print(scale, r, "truth", bool(truth), "mean allowed dark / both", *limits)
            for i, spans in enumerate(limits):
                common[i] = [[max(a, c), min(b, d)] for a, b in common[i] for c, d in spans
                             if max(a, c) <= min(b, d)]
        print("common clock, resolved rows", scale, common)


if __name__ == "__main__":
    study()
