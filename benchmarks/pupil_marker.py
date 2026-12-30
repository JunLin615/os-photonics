"""Independent narrow marker for #1170, #7 comment 8225333475."""
from copy import deepcopy
from fractions import Fraction
import json
import sys
import numpy as np
from os_photonics.pupil_marker import solve,compare
from pupil_center import generate,detector,line,oracle
from pupil_transfer import draw


def data():
    rng = np.random.default_rng(7541)
    frames = []
    grid = [533.5,534,534.5]
    for i,curve in enumerate(((.8,.2,.8),(.15,.5,.85),(.7,.5,.3))):
        share = np.interp(534.375,grid,curve)
        row = draw(rng,"m"+str(i),share,1-share)
        row.update(split="fit" if i<2 else "holdout",gain_ratio=[1,1],
                   table=[[x,[v,v],[round(1-v,2)]*2] for x,v in zip(grid,curve)])
        frames.append(row)
    return dict(source="hypothetical independent marker",kind="synthetic",marker_nm=[533.5,534.5],
                frames=frames,risk=.01,stationary_line=True,independent_poisson=True,
                simultaneous=True,unsaturated=True,stable_dark=True),share


def check(marker,result):
    grid = np.linspace(533.5,534.5,10001)
    valid = np.ones_like(grid,dtype=bool)
    for row in marker["frames"]:
        raw = result["counts"][row["id"]]
        p = np.interp(grid,[x for x,_,_ in row["table"]],[v[0] for _,v,_ in row["table"]])
        low,high = np.zeros_like(p),np.full_like(p,np.inf)
        for key,rate in (("T",p),("C",1-p)):
            a,b = raw["on_means"][row["id"]][key]
            c,d = raw["dark_mean"][key]
            low,high = np.maximum(low,(a-d)/rate),np.minimum(high,(b-c)/rate)
        valid &= low<=high
        if row["split"]=="fit" and row!=marker["frames"][-2]:
            continue
        name = "fit_nm" if row["split"]=="fit" else "joint_nm"
        predicted = np.any([(x<=grid)&(grid<=y) for x,y in result[name]],axis=0)
        assert np.array_equal(valid,predicted)


if __name__=="__main__":
    marker,truth = data()
    case,_,share,ratio = generate(np.random.default_rng(7527),.004,32,detector)
    spec = case["spectrometer"]
    del spec["photon_anchor_nm"]
    spec["source_interval_nm"] = [531.5,532.5]
    case.update(marker=marker,marker_minus_center_nm=[1.995,2.005],independent_marker=True)
    if "--export" in sys.argv:
        print(json.dumps(case))
        raise SystemExit
    first = dict(marker,frames=marker["frames"][::2])
    for study in (first,marker):
        audit = compare(**study)
        check(study,audit)
        print(audit["fit_nm"],audit["joint_nm"],audit["holdout"],flush=True)
    a,b = audit["holdout"][0]["share"]
    assert a<=truth<=b and b-a<=.01
    assert any(a<=534.375<=b for a,b in audit["fit_nm"])
    bad = deepcopy(marker)
    bad["frames"][-1]["T"] += 1000000
    rejected = compare(**bad)
    assert rejected["status"]=="holdout_mismatch"
    assert rejected["fit_nm"]==audit["fit_nm"] and rejected["holdout"]==audit["holdout"]
    residual = .996*oracle(16,5,.375)+.004*line(690,8)
    for grid in ([1,1],[4,2]):
        result = solve(**dict(case,calibration_grid=grid))
        print(grid,result["status"],result.get("residual_W"),result.get("matched"),flush=True)
        branch, = result["branches"]
        print(branch.get("holdout"),branch.get("fit_intervals_nm"),flush=True)
        assert any(x<=532.375<=y for x,y in branch["fit_intervals_nm"])
        witness = result["joint_witness"]
        if witness:
            center,wl,offset = [Fraction(witness[k]) for k in ("center_nm","marker_nm","marker_minus_center_nm")]
            assert wl==center+offset and Fraction("1.995")<=offset<=Fraction("2.005")
            assert any(x<=wl<=y for x,y in audit["joint_nm"])
        ok = result["status"]=="below"
        for row,key,x,width in zip(branch["holdout"],("ratio","share"),(ratio,share),(.003,.05)):
            a,b = row[key]
            assert a<=x<=b
            ok &= b-a<=width
        assert result["residual_W"][0]<=residual<=result["residual_W"][1]
        print("Pass",ok,flush=True)
