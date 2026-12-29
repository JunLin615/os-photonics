"""Synthetic finite-slit control for detector_redesign.py's nominal plate."""
import json
import sys

from os_photonics import solve
from os_photonics.redistribute import redistribute, minimax
from os_photonics.slit_identify import identify
from os_photonics.slit_margin import worst_gap, alignment_budget, angular_envelope


def assess_linear_model(cases,coeff,layers):
    # Both former holdouts now participate in design.
    points = [(45,687.25),(46,687.25),(45,581.375)]

    def evaluate(recipe,gradient):
        requests = []
        for incidence,wavelength in points:
            for i,c in enumerate(cases):
                stack = dict(c["stack"],layers=recipe,angle_deg=incidence,
                             wavelength_nm=532 if i<2 else wavelength)
                request = dict(c,stack=stack,slit_sensitivity=gradient)
                request.pop("slit_shift_nm")
                requests.append(request)
        fields = [v["result"] for v in solve(requests)]
        assert all(v["status"]=="sampled" for v in fields)
        rows = []
        for i in range(0,len(fields),4):
            angular = [f["angular"] for f in fields[i:i+4]]
            cost = sum(c*v["slit_T"] for c,v in zip(coeff,angular))
            row = dict(baseline=cost)
            if gradient:
                assert max(v["sensitivity_change_per_nm"] for v in angular)<1e-8
                row["slopes"] = [sum(c*v for c,v in zip(coeff,column))
                                 for column in zip(*(v["slit_T_per_nm"][:-1] for v in angular))]
            rows.append(row)
        return rows

    rows = evaluate(layers,True)
    weights = [[0,i,100-i] for i in range(101)]
    small = minimax(layers,rows,.25,8,24,weights)
    large = minimax(layers,rows,.25,15,120,weights)
    assert 9e-9<small["lower"]<=small["upper"]<10e-9
    assert large["lower"]<=large["upper"]<0
    actual = [v["baseline"] for v in evaluate(large["layers"],False)]
    assert min(actual)>20e-9
    print(json.dumps(dict(points=points,small_bounds_W=[small["lower"],small["upper"]],
                          expanded_delta_ticks=large["delta_ticks"],predicted_W=large["costs"],
                          recomputed_W=actual)))


def compare(table, angle_deg=45):
    device = table["device"]
    if (device["coherence"] != 0 or len(device["layers"]) != 32
            or device["substrate_thickness_nm"] != 1e6):
        raise ValueError("Expected nominal detector_redesign.py export")
    # Reuse the prescription only. Power rows have no phase information.
    source = "synthetic coherent lines on nominal doubled D490"
    cases = []
    for slit in ([[-150000,150000]] if angle_deg==45 else [])+[[380000,680000]]:
        for wavelength in (532, 687.25):
            for pol in ("s", "p"):
                stack = dict(device, coherence=1, angle_deg=angle_deg, wavelength_nm=wavelength,
                             polarization=pol)
                cases.append(dict(task="walkoff", stack=stack, source=source,
                                  waist_nm=300000, slit_nm=slit, angular_samples=128,
                                  slit_sensitivity=angle_deg==45 and slit[0]>0,
                                  slit_shift_nm=[-100000,100000]))
    answers = solve(cases)
    reports = []
    for offset in range(0,len(cases),4):
        rows, scans, errors = [], [], []
        for i in range(offset, offset+4):
            result = answers[i]["result"]
            angular = result["angular"]
            if result["status"] != "sampled":
                raise ValueError("Unresolved collection grid")
            stack = cases[i]["stack"]
            scans.append(angular['slit_T_shift_samples'])
            errors.append(angular['slit_T_shift_error'])
            rows.append(dict(wavelength_nm=stack["wavelength_nm"], polarization=stack["polarization"],
                             shift_band=[min(scans[-1][32:97])-errors[-1],
                                         max(scans[-1][32:97])+errors[-1]],
                             collected=angular["slit_T"], whole=angular["T"],
                             grid_change=angular["change"], minus_rigid=angular["minus_rigid"]["slit_T"]))
        # Independent lines and orthogonal polarizations add in power.
        s, p, a, b = [r["collected"] for r in rows]
        signal_W = 1e-6*(a+b)/2
        limit = (.1*signal_W/1e-3-s)/(p-s)
        ratios = [1e-3*((1-x)*s+x*p)/signal_W for x in (.02, .03)]
        # Constraint pump - 0.1 signal, evaluated at one physical position.
        coeff = [.973e-3,.027e-3,-.05e-6,-.05e-6]
        gap = [sum(c*v for c,v in zip(coeff,point)) for point in zip(*scans)][32:97]
        error = sum(abs(c)*e for c,e in zip(coeff,errors))
        independent = [sum(c*r["shift_band"][j if c>0 else 1-j]
                           for c,r in zip(coeff,rows)) for j in (0,1)]
        if cases[offset]['slit_nm'][0]>0:
            grid = [(i-64)*1562.5 for i in range(129)]
            alignment = dict(source=source, prescription=dict(device,coherence=1),
                             angle_deg=angle_deg, scope="300 um Gaussian radius, discrete angular grid 256",
                             slit_nm=cases[offset]["slit_nm"], limit=.1,
                             pump_shift_nm=grid[32:97], signal_shift_nm=grid,
                             pump_nm=532, signal_nm=687.25,
                             input_pump_sp_W=coeff[:2], input_signal_sp_W=[.5e-6,.5e-6],
                             pump_W=[coeff[0]*s+coeff[1]*p for s,p in zip(*scans[:2])][32:97],
                             signal_W=[.5e-6*(s+p) for s,p in zip(*scans[2:])],
                             pump_error_W=coeff[0]*errors[0]+coeff[1]*errors[1],
                             signal_error_W=.5e-6*sum(errors[2:]))
        if angle_deg==45 and offset:
            angles = [v["result"]["angular"] for v in answers[offset:offset+4]]
            assert max(v["sensitivity_change_per_nm"] for v in angles)<1e-8
            slopes = [sum(c*f for c,f in zip(coeff,column))
                      for column in zip(*(v["slit_T_per_nm"] for v in angles))]
            dominant = max(range(len(device["layers"])),key=lambda j:abs(slopes[j]))
            scale_slope = sum(d["thickness_nm"]*v for d,v in zip(device["layers"],slopes))
            assert dominant==26 and -2.67e-9<slopes[dominant]<-2.66e-9
            assert -4.10e-6<scale_slope<-4.08e-6
            # Full recalculation at the same physical slit and incidence.
            layers = [dict(v,thickness_nm=.9995*v["thickness_nm"]) for v in device["layers"]]
            shifted = solve([dict(v,stack=dict(v["stack"],layers=layers),
                                  slit_sensitivity=False,slit_shift_nm=[0,0]) for v in cases[offset:]])
            assert all(v["result"]["status"]=="sampled" for v in shifted)
            direct = sum(c*v["result"]["angular"]["slit_T"] for c,v in zip(coeff,shifted))
            assert .74e-9<direct<.75e-9
            print(json.dumps(dict(gap_per_nm_W=slopes,scale_slope_W=scale_slope,
                                  predicted_W=gap[32]-.0005*scale_slope,thin_W=direct)))
            trial = redistribute(device["layers"],slopes[:-1],.25,2,4)
            assert all(sum(v for d,v in zip(device["layers"],trial["delta_ticks"])
                           if d["material_id"]==key)==0 for key in ("H","L"))
            # Exact runs at the training point and two held-out conditions.
            recheck = []
            for incidence,signal_nm in [(45,687.25),(46,687.25),(45,581.375)]:
                for i,v in enumerate(cases[offset:]):
                    stack = dict(v["stack"],layers=trial["layers"],angle_deg=incidence,
                                 wavelength_nm=532 if i<2 else signal_nm)
                    recheck.append(dict(v,stack=stack,slit_sensitivity=False,slit_shift_nm=[0,0]))
            rows_checked = [v["result"] for v in solve(recheck)]
            assert all(v["status"]=="sampled" for v in rows_checked)
            gaps = [sum(c*v["angular"]["slit_T"] for c,v in zip(coeff,rows_checked[i:i+4]))
                    for i in (0,4,8)]
            assert -4.2e-9<gaps[0]<-4e-9 and min(gaps[1:])>15e-9
            print(json.dumps(dict(delta_ticks=trial["delta_ticks"],exact_gaps_W=gaps,
                                  linear_gap_W=gap[32]+trial["predicted_change"])))
            assess_linear_model(cases[offset:],coeff,device['layers'])
        reports.append(dict(slit_nm=cases[offset]["slit_nm"], rows=rows, signal_W=signal_W,
                            shared_gap_W=[min(gap)-error,max(gap)+error],
                            independent_gap_W=independent,shift_nm=[-50000,50000],
                            pump_p_fraction_at_10pct=limit, ratios_at_2_and_3pct=ratios))
    return (*reports,alignment)


if __name__ == "__main__":
    # Exact discrete optimum including a saturated receiving layer.
    from itertools import product
    sample = [dict(material_id="A",thickness_nm=d,bounds_nm=[.1,.5]) for d in [.4,.2,.3,.3]]
    costs = [-3,2,1,0]
    check = redistribute(sample,costs,.1,2,3)
    best = min(sum(a*b for a,b in zip(costs,ds)) for ds in product(range(-2,3),repeat=4)
               if sum(ds)==0 and sum(map(abs,ds))<=6
               and all(1<=v+d<=5 for v,d in zip([4,2,3,3],ds)))
    assert abs(check["predicted_change"]-.1*best)<1e-12
    scenarios = [dict(baseline=1.,slopes=costs),dict(baseline=.8,slopes=costs[::-1])]
    bound = minimax(sample,scenarios,.1,2,3,[[i,10-i] for i in range(11)])
    actual = min(max(s["baseline"]+.1*sum(a*b for a,b in zip(s["slopes"],ds)) for s in scenarios)
                 for ds in product(range(-2,3),repeat=4) if sum(ds)==0 and sum(map(abs,ds))<=6
                 and all(1<=v+d<=5 for v,d in zip([4,2,3,3],ds)))
    assert bound["lower"]-1e-12<=actual<=bound["upper"]+1e-12
    with open(sys.argv[1], encoding="utf8") as stream:
        table = json.load(stream)
    misplaced, aligned, model = compare(table)
    assert misplaced["signal_W"] < 5e-9
    assert .54e-6 < aligned["signal_W"] < .56e-6
    assert .027 < aligned["pump_p_fraction_at_10pct"] < .028
    low, high = aligned["ratios_at_2_and_3pct"]
    assert low < .1 < high
    assert aligned["shared_gap_W"][1] < -1.2e-9
    assert aligned["independent_gap_W"][0] < 0 < aligned["independent_gap_W"][1]
    bounds = [worst_gap(model,r) for r in (0,12000,15000,50001)]
    assert [b["status"] for b in bounds] == ["within","within","exceeds_somewhere","unresolved"]
    assert abs(bounds[0]["maximum_gap_W"][1]-aligned["shared_gap_W"][1])<1e-18
    budgets = [alignment_budget(model,w) for w in (500e-9,520e-9)]
    assert [(v["last_within"]["relative_nm"],v["first_failure"]["relative_nm"])
            for v in budgets] == [(13603,13623),(6202,6214)]
    assert budgets[0]["first_failure"]["leak_excess"]["status"]=="exceeds_somewhere"
    assert budgets[1]["first_failure"]["signal_shortfall"]["status"]=="exceeds_somewhere"
    # Analytic linear signal with minimum at y = 1+r.
    control = dict(pump_shift_nm=[-1,1],signal_shift_nm=[-10,10],source="synthetic",
                   pump_W=[0,0],signal_W=[20,0],limit=1,pump_error_W=0,signal_error_W=.25)
    result = alignment_budget(control,5)
    assert result["unresolved_integer_nm"]==[4,4]
    assert alignment_budget(control,12)["last_within"] is None
    assert alignment_budget(dict(control,signal_error_W=0),0)["first_failure"] is None
    # Synthetic readings rounded in nW. Predict a third offset without fitting it.
    measurement = dict(source="synthetic 687.25 nm signal only",shift_nm=[-50000,50000],
                       throughput=[.8,1],predict_offset_nm=-25000,fixed_linear_response=True,
                       readings=[dict(offset_nm=0,power_W=525.776e-9,error_W=.2e-9)])
    single = identify(model,measurement)
    assert single["shift_nm"]==[-50000,50000] and single["throughput"][0]<.957
    measurement["readings"].append(dict(offset_nm=25000,power_W=499.151e-9,error_W=.2e-9))
    joint = identify(model,measurement)
    assert 48900<joint["shift_nm"][0]<49100 and joint["throughput"][0]>.997
    assert joint["prediction_W"][0]<542.93564e-9<joint["prediction_W"][1]
    assert identify(model,dict(measurement,predict_offset_nm=51000))["status"]=="unresolved"
    assert identify(model,dict(measurement,throughput=[.8,.9]))["status"]=="inconsistent"
    print(json.dumps({k:v for k,v in joint.items() if k!="pieces"}))
    # Add one common post-gain background, then constrain it independently.
    raw = dict(measurement,background_W=[0,80e-9],predict_offset_nm=-50000,
               readings=[dict(offset_nm=d,power_W=p*1e-9,error_W=.2e-9)
                         for d,p in [(0,528.642),(25000,513.198),(-25000,534.726)]])
    prior = identify(model,raw)
    dark = identify(model,dict(raw,background_W=[39.8e-9,40.2e-9]))
    assert prior["throughput"][0]<.83 and prior["throughput"][1]>.97
    assert .89<dark["throughput"][0]<.9<dark["throughput"][1]<.91
    for v in (prior,dark):
        assert v["shift_nm"][0]<25000<v["shift_nm"][1]
        assert v["prediction_W"][0]<531.116e-9<v["prediction_W"][1]
        print(json.dumps({k:w for k,w in v.items() if k!="pieces"}))
    # Two measurements of the same constant response cannot use
    # different backgrounds, even when both fit separately.
    unequal = dict(raw,readings=[dict(offset_nm=0,power_W=p*1e-9,error_W=1e-9)
                                 for p in (510,540)])
    assert identify(model,unequal)["status"]=="inconsistent"
    jitter = dict(raw,background_W=[39.8e-9,40.2e-9],predict_error_nm=2000,
                  readings=[dict(r,offset_error_nm=2000) for r in raw["readings"]])
    assert identify(model,jitter)["status"]=="unresolved"
    uncertain = identify(model,dict(jitter,shift_nm=[-40000,40000]))
    assert 22300<uncertain["shift_nm"][0]<22400 and 28000<uncertain["shift_nm"][1]<28100
    print("Dither range nm",uncertain["shift_nm"])
    # f(x)=|x|. With ±1 positional uncertainty and measured 1.5,
    # the two allowed sets are [-1,-.5] and [.5,1].
    vee = dict(source="synthetic",signal_W=[2,0,2],signal_shift_nm=[-2,0,2],signal_error_W=0)
    test = dict(measurement,throughput=[1,1],shift_nm=[-1,1],predict_offset_nm=0,
                readings=[dict(offset_nm=0,offset_error_nm=1,power_W=1.5,error_W=0)])
    two = identify(vee,test)
    assert two["prediction_W"]==[.5,1] and two["background_W"]==[0,0]
    assert identify(vee,dict(test,predict_error_nm=1))["prediction_W"]==[0,2]
    if len(sys.argv)>2:
        with open(sys.argv[2],"x",encoding="utf8") as stream:
            json.dump(model,stream,allow_nan=False)
    if len(sys.argv)>3:
        angular = dict(shared_incoherent_weights=True,
                       cases=[compare(table,44)[-1],model,compare(table,46)[-1]])
        with open(sys.argv[3],"x",encoding="utf8") as stream:
            json.dump(angular,stream,allow_nan=False)
        result = angular_envelope(angular,45,0)
        assert result["status"]=="exceeds_somewhere"
        assert 3.8e-9 < result["maximum_gap_W"][0] < 4.1e-9
        assert sorted(v["status"] for v in result["trials"])==["exceeds_somewhere","within"]
        print(json.dumps(result))
        narrow, broad = [angular_envelope(angular,45,0,r) for r in (.50,.51)]
        assert narrow["status"]=="within" and broad["status"]=="exceeds_somewhere"
        # With a common mean of 45, equal weights on 44 and 46 are
        # necessary. At 0.5 deg RMS, each is at most 1/8.
        extreme = next(v for v in narrow["trials"] if len(v["weights_deg"])==3)
        assert extreme["weights_deg"]==[[44,.125],[45,.75],[46,.125]]
        assert -4e-11 < narrow["maximum_gap_W"][1] < -3e-11
        assert 1e-11 < broad["maximum_gap_W"][0] < 2e-11
        impossible = dict(angular,cases=angular["cases"][::2])
        assert angular_envelope(impossible,45,0,.9)["status"]=="inconsistent"
        print(json.dumps(dict(rms_half=narrow["maximum_gap_W"],rms_wide=broad["maximum_gap_W"])))
    print(json.dumps(dict(misplaced=misplaced, aligned=aligned,bounds=bounds,budgets=budgets),allow_nan=False))
