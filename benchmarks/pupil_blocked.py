"""Shared Poisson offsets under the wing ambiguity, issue #7 comment 8223816496."""
import json
import numpy as np
from os_photonics.pupil_spectrometer import compare
from pupil_wings import filters, inputs, measure, offsets, oracle, simulate


def replay(audit):
    # Independently integrate every reported mixture weight against
    # the original photon response, including the color analyzer.
    x,w = np.polynomial.legendre.leggauss(6)
    witness = audit["witness"]
    masses = np.array(witness["masses"]).reshape(4,2)
    assert abs(masses.sum()-1)<1e-12 and masses.min()>=0
    for port,dark in witness["dark_mean"].items():
        low,high = audit["dark_mean"][port]
        assert low<=dark<=high
    for key,row in witness["frames"].items():
        k = int(key)
        values = np.zeros(2)
        for i in range(3):
            for z,weight in zip(x,w):
                y = (1+z)/2
                density = (1-y)*masses[i]/(8 if i==0 else 16)+y*masses[i+1]/(8 if i==2 else 16)
                wl = 532+offsets[i]+16*y
                eff = (1-y)*filters[k][i]+y*filters[k][i+1]
                pair = density*eff if k>=4 else np.array([eff,1-eff])*density.sum()
                values += weight*8*wl*pair
        for port,r in zip(("T","C"), values):
            expected = witness["dark_mean"][port]+row["scale"]*r
            assert abs(expected-row["means"][port]) < 1e-7
            low,high = audit["on_means"][key][port]
            assert low-1e-7 <= expected <= high+1e-7


rng = np.random.default_rng(7091)
passed = []
for sign,value in zip((1,-1),oracle(16,5)):
    dark = dict(id="blocked",duration_ratio=8,T=int(rng.poisson(1600000)),C=int(rng.poisson(320000)))
    rows,shares = simulate(sign,rng)
    rows[-1]["split"]="holdout"
    study = dict(source="synthetic wings with dark",kind="synthetic",photon_anchor_nm=532,
                 mixture_axes=[[1,0,0],[-1,0,0]],offsets_nm=offsets,simultaneous=True,
                 independent_dark_free=False,unsaturated=True,fixed_shape=True,
                 complete_support=True,frames=rows,dark=dark,stable_poisson_dark=True)
    out = json.loads(json.dumps(measure(**inputs,spectrometer=study),allow_nan=False))
    audit = out["spectrum"]
    if audit.get("witness"):
        replay(audit)
    a,b = audit["holdout"][0]["share"]
    lo,hi = out["residual_W"]
    corrupted = rows[:-1]+[dict(rows[-1],T=rows[-1]["T"]+200000)]
    bad = compare(**dict(study,frames=corrupted),alpha=.025)
    assert bad["component_rays"]==audit["component_rays"]
    naive = compare(**dict(study,dark=None,stable_poisson_dark=False,independent_dark_free=True),
                    alpha=.025)
    print(sign,shares[-1],a,b,lo,hi,out["status"],bad["status"],naive["status"])
    passed.append(out["status"]==("above" if sign>0 else "below") and lo<=value<=hi
                  and a<=shares[-1]<=b and b-a<=.05 and bad["status"]=="holdout_mismatch")
    assert compare(**dict(study,stable_poisson_dark=False),alpha=.025)["status"]=="unresolved"
assert all(passed)

# A half splitter requires T-C to be the same background contrast
# across rows. Each row alone can fit a different contrast.
pair = dict(gain_ratio=[1,1],response=[[.5,.5],[.5,.5]])
control = dict(source="synthetic conflict",kind="synthetic",offsets_nm=[0,1],alpha=.05,
               independent_dark_free=False,stable_poisson_dark=True,simultaneous=True,
               fixed_shape=True,complete_support=True,unsaturated=True,
               dark=dict(id="off",duration_ratio=.001,T=10,C=10),
               frames=[dict(pair,id="a",split="fit",T=12000,C=10000),
                       dict(pair,id="b",split="holdout",T=10000,C=12000)])
result = compare(**control)
assert result["holdout"][0]["not_excluded"] and result["status"]=="unresolved"
assert result["joint_masses"] is None and result["witness"] is None
for row in result["on_means"].values():
    assert row["T"][0]>row["C"][1] or row["C"][0]>row["T"][1]
conflict = dict(control["frames"][1],T=0)
bad = compare(**dict(control,frames=[control["frames"][0],conflict]))
assert bad["status"]=="holdout_mismatch" and bad["observed"]["b"] is None
assert compare(**dict(control,frames=[dict(conflict,split="fit"),
                                    dict(control["frames"][0],split="holdout")]))["status"]=="fit_mismatch"
