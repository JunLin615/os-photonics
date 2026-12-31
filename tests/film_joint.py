"""Shared drift in two synthetic comb receivers, with simultaneous gated logs."""
from copy import deepcopy
from pathlib import Path
from runpy import run_path
import numpy as np
from os_photonics import film_campaign, space_paths as sp

data = run_path(str(Path(__file__).with_name("space_comb.py")))
options = deepcopy(data["job"])
windows = options.pop("windows")
film = options.pop("film")
del film["process"]
exposure = dict(film=film, feedback=options)
lot = dict(center=dict(process=dict(batch=dict(scale=1.0005)), bath_shift_K=0.),
           axis=[["process", "batch", "scale", .0005]], knots=[-1., 1.])
calibration = dict(references=dict(shared=dict(clock_s=[0, 1], source="synthetic",
                                               re0=1., im0=0., re1=1., im1=0.)),
                   axes=dict(drift=[["references", "shared", "re1", .001],
                                    ["references", "shared", "im1", .002]]),
                   knots=dict(drift=[-1., 1.]))
models = {}
meters = {}
waves = [600, 603]
for m, factor in (("D", 1.), ("E", 1.5)):
    cal = dict(wavelengths_nm=waves, responsivity_A_W=[2., .5*factor], phase_rad=[0., .8],
               plane="combiner", source="synthetic calibration", transfers=[None, "shared"])
    models[m] = dict(source="synthetic", dark_A=1e-7, observations=[], comb=cal)
    meters[m] = dict(clock_s=[0, 1], offset_A=[[0, 0]]*2, inverse_gain=[[1, 1]]*2)


def direct(receiver, window, standard=False):
    # Independent quadrature, true thickness at lower knot, drift at upper knot.
    a, b = window["gate_s"]
    t = a+(np.arange(200000)+.5)*((b-a)/200000)
    clock = .75 if standard else 1.
    field = np.zeros_like(t, complex)
    for k, wave in enumerate(waves):
        z = [.04, .03j][k]
        if not standard:
            z = 0j
            n = 1200/wave
            r = (n-1)/(n+1)
            for order in (1, 3):
                delay = (.048+.012*order*2*n)/sp.C
                phase = 2*np.pi*(.048+.012*order*n)*1e6/wave
                amp = np.interp(t-delay, data["times"], data["emitted"][:, 4*k])
                amp[t < delay] = 0.
                z += .8*(-1j)**k*(1-r*r)*r**(order-1)*np.exp(1j*phase)*amp
        cal = models[receiver]["comb"]
        gain = np.sqrt(cal["responsivity_A_W"][k])*np.exp(1j*cal["phase_rad"][k])
        field += z*gain*(1+k*clock*(.001+.002j))*np.exp(-2j*np.pi*t*sp.C*1e6/wave)
    return np.mean(abs(field)**2)+1e-7


rows = []
log = ["id,receiver,acquisition,clock_s,current_A,half_width_A"]
expected = {}
for name, split, m, i in [("fit", "hot", "D", 1), ("p", "probe", "D", 1),
                          ("q", "probe", "E", 2), ("validation", "blind", "E", 2),
                          ("target", "system", "E", 2)]:
    window = windows[i]
    row = dict(id=name, split=split, lot="A", receiver=m, clock_s=0 if split == "hot" else 1,
               exposure="part" if split in ("blind", "system") else "witness",
               detector=dict(plane="combiner", analyzers=window["analyzers"]),
               gate_s=window["gate_s"], error_A=1e-8, source="synthetic",
               kind="target" if split in ("probe", "system") else "synthetic")
    if split == "probe":
        row["half_width_A"] = 5e-9
        expected[name] = direct(m, window)
        log.append(f"{name},{m},sample-{name},1,{expected[name]},5e-9")
    else:
        row["interval_A"] = [0, .01]
    rows.append(row)
# The phase standard is acquired before the probes on the same slow clock.
anchor = direct("D", windows[2], True)
rows.append(dict(id="anchor", split="anchor", receiver="D", lot="A", clock_s=.75,
                 gate_s=windows[2]["gate_s"], kind="synthetic", source="synthetic",
                 signal=dict(wavelengths_nm=waves, plane="combiner", projected_sqrt_W=[[.04, 0], [0, .03]]),
                 interval_A=[anchor-1e-9, anchor+1e-9], error_A=1e-8))
study = dict(models=models, meters=meters, lots=dict(A=lot), max_cells=2, calibration=calibration,
             exposures=dict(witness=exposure, part=deepcopy(exposure)), records=rows,
             hypotheses={k: dict(weight=1, bounds=[[["lot", "A"], bounds]])
                         for k, bounds in (("thin", [-1., -.9]), ("thick", [.9, 1.]))})
job = dict(study=study, costs=dict(p=2, q=2), budget=3, unit="synthetic minutes",
           bundles=dict(both=dict(ids=["p", "q"], cost=3)),
           rounds=[dict(id="both", log=dict(csv_text="\n".join(log), kind="synthetic",
                                            source="synthetic quadrature", permission="example"))])
answer = film_campaign.solve(**job)
report = answer["report"]
print(report["status"], report["midpoint_failures"], report.get("posterior", [])[:2])
assert answer["history"][0]["recommended"] == ["p", "q"]
assert answer["history"][0]["options"][-1]["separation"] == 1
np.testing.assert_allclose(report["tables"]["anchor"]["current_A"][1], anchor, atol=1e-12, rtol=0)
assert report["status"] == "conditional"
assert answer["spent"] == 3 and answer["history"][0]["acquisitions"] == dict(p="sample-p", q="sample-q")
assert report["labels"][1] == ["reference", "drift"] and report["posterior"][1][0] > .9
for k, truth in expected.items():
    actual = report["tables"][k]["current_A"][1]
    print(k, actual, truth)
    np.testing.assert_allclose(actual, truth, atol=5e-9, rtol=0.)
rows[3]["interval_A"] = [1., 2.]
changed = film_campaign.solve(**job)
assert changed["report"]["bands"]["validation"]["check"] == "outside"
assert changed["history"] == answer["history"]
assert changed["report"]["cells"] == report["cells"]
assert changed["report"]["bands"]["target"] == report["bands"]["target"]

# Every marginal support overlaps, but the simultaneous boxes cannot intersect.
x, y = [0, 1], [2, 3]
scores = dict(p=dict(score=0, by_hypothesis_A=dict(a=[x, y], b=[x, y])),
              q=dict(score=0, by_hypothesis_A=dict(a=[x, y], b=[y, x])))
weights = {k: dict(weight=1.) for k in ("a", "b")}
assert film_campaign._score(["p", "q"], scores, weights) == (1., [["a", "b"]])
scores["q"]["by_hypothesis_A"]["b"][0] = [1, 2]
assert film_campaign._score(["p", "q"], scores, weights) == (0., [])
rows[2]["clock_s"] = .9
with np.testing.assert_raises_regex(ValueError, "simultaneous"):
    film_campaign.solve(**job)
