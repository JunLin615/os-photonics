"""Zero-frequency derivative, independent cold kernel and guarded range."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_shoot import shoot
from os_photonics.guided_depth_harmonic import depth_harmonic


def check():
    data = example()
    spec = dict(pump=data["pump"], thermal=data["thermal"], incident_W=.2, bath_K=300.)
    options = dict(nodes=33, tolerance=1e-9, max_nodes=2049, peak_W=.002)
    dc = depth_harmonic(**spec, **options, frequency_Hz=0.)
    assert dc["status"] == "computed"
    a, b = [shoot(**dict(spec, incident_W=.2+s*1e-5), steps=512, residual_limit=1e-11)
            for s in (1, -1)]
    for key, tol in (("top_K", 1e-7), ("absorbed_W", 1e-9)):
        assert abs(dc[key]-(a[key]-b[key])*100) <= tol

    # Load the example's independent Airy and heat propagation control
    # by path so isolated installed tests don't import the source package.
    import runpy
    from pathlib import Path
    path = Path(__file__).resolve().parents[1]/"examples"/"guided_depth_harmonic.py"
    control = runpy.run_path(str(path))["constant"]
    hz = 40000.
    cold = dict(spec, pump=dict(spec["pump"], dn_dK=0., dk_dK=0.))
    ref = control(cold, hz, options["peak_W"])
    for frozen in (False, True):
        row = depth_harmonic(**cold, **options, frequency_Hz=hz, frozen=frozen)
        assert row["status"] == "computed"
        for key, expected, tol in zip(("top_K", "absorbed_W", "support_W"), ref, (1e-7, 1e-9, 1e-9)):
            assert abs(row[key]-expected) <= tol
    hot = depth_harmonic(**spec, **options, frequency_Hz=hz)
    fixed = depth_harmonic(**spec, **options, frequency_Hz=hz, frozen=True)
    assert abs(hot["absorbed_W"]-fixed["absorbed_W"]) > .01*abs(hot["absorbed_W"])+1e-9
    assert np.isclose(fixed["absorbed_W"].imag, 0., atol=1e-12)
    for upper, stage in ((303., "steady"), (304.08, "harmonic")):
        limited = dict(spec, pump=dict(spec["pump"], valid_K=[300., upper]))
        row = depth_harmonic(**limited, **options, frequency_Hz=0.)
        assert row["stage"] == stage and row["status"] == "unresolved_range"
        assert "top_K" not in row


if __name__ == "__main__":
    check()
