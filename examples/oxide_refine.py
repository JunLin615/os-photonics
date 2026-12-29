"""Local search and separate audit of a hypothetical front coating."""
import json
import math
from os_photonics import session
from oxide_transfer import TABLE, TICKS, characteristic, detector_curves, interpolate

FROZEN = [203,328,257,403,290,380,246,367,261,386,278,380,233,342,204,364]
SOURCE = "hypothetical F16, published constants " + TABLE["publication"]


def coating(ticks):
    layers = []
    for i, tick in enumerate(ticks):
        m = TABLE["media"][i % 2]
        law = dict(source=m["source"], samples=[[1000*w,n,k] for w,n,k in m["rows_um"]])
        layers.append(dict(n=law,material_id=m["name"],bounds_nm=[50,110],thickness_nm=.25*tick))
    return dict(substrate_n=1.52,layers=layers)


def targets(angles, step):
    curves = detector_curves()
    pump, signal = [], []
    for a in angles:
        rows = []
        for pol in ("s","p"):
            pump.append(dict(angle_deg=a,polarization=pol,wavelength_nm=532,weight=1))
            for j in range(round(350/step)):
                w = 550+(j+.5)*step
                weight = w*interpolate(curves["power_W_nm"],w)*interpolate(curves["quantum_efficiency"],w)
                rows.append(dict(angle_deg=a,polarization=pol,wavelength_nm=w,weight=weight))
        signal.append(dict(id=f"signal{a}", quantity="T", direction="max", weight=1,
                           limit=.7, reduction="mean", samples=rows))
    return [dict(id="reflect",quantity="R",direction="max",weight=1,limit=.8,
                 reduction="worst",samples=pump), *signal]


def settings(delta):
    return dict(source=SOURCE,allowed_materials=["Ta2O5","SiO2"],
                scenarios=[dict(id="thin",relative=-delta),dict(id="thick",relative=delta)])


def audit(run, ticks, angles, step, delta):
    case = dict(task="design",**settings(delta),targets=targets(angles,step),
                candidates=[dict(id="audit",stack=coating(ticks))])
    result = run(case)["result"]["evaluated"][0]
    assert result["process_compatible"]
    return {row["condition"]:[m["worst"] if m["id"]=="reflect" else m["mean"]
                              for m in row["metrics"]] for row in result["cases"]}


if __name__ == "__main__":
    with session() as run:
        fit = run(dict(task="refine", **settings(.01), stack=coating([244,368]*8),
                       targets=targets([40,50],14), memory=6, max_evaluations=65,
                       quantum_nm=.25))["result"]
        candidate = fit["quantized"]
        assert candidate["training"]["binding"]["score"] > fit["initial"]["binding"]["score"]
        # Live search may follow a different path on other platforms.
        blind = audit(run,candidate["ticks"],[42,45,48],2.5,.005)
        print(json.dumps(dict(status=fit["status"],initial=fit["initial"]["binding"],
                              trained=candidate["training"]["binding"],ticks=candidate["ticks"],
                              blind_angles=[42,45,48],blind=blind)))
        angles = [40,42,45,48,50]
        old = audit(run,TICKS,angles,2.5,.01)
        revised = audit(run,FROZEN,angles,2.5,.01)
        coarse = audit(run,FROZEN,angles,5,.01)
        change = max(abs(x-y) for key in revised for x,y in zip(revised[key],coarse[key]))
        assert change < .003
        assert .316 < old["thin"][0] < .317 and .674 < revised["thin"][0] < .676
        assert revised["nominal"][-1] > .70 and revised["thick"][1] < .58
        print(json.dumps(dict(angles=angles,original=old,frozen=revised,step_change=change)))


        # Enclose the entire count integral at the nominal 50 degree point.
        case = dict(task="bandbound",stack=coating(FROZEN),range_nm=[550,900],
                    angle_deg=50,receiver=detector_curves(),max_intervals=256,tolerance=.0025)
        bands = {}
        for method in ("transmission","taylor"):
            outputs = run([dict(case,method=method,polarization=p) for p in ("s","p")])
            if method == "taylor":
                assert all(o["result"]["status"] == "bounded" for o in outputs)
            bands[method] = [sum(o["result"]["mean_T"][i] for o in outputs)/2 for i in range(2)]
        low, high = bands["taylor"]
        assert .70 < low < revised["nominal"][-1] < high < .703
        assert bands["transmission"][0] < .70 < bands["transmission"][1]
        print(json.dumps(dict(nominal_50_deg=bands)))

        for delta in (.0001,.001):
            sweep = dict(case,method="taylor",scale_range=[1-delta,1+delta],tolerance=.0001)
            results = run([dict(sweep,polarization=p) for p in ("s","p")])
            low, high = [sum(o["result"]["mean_T"][i] for o in results)/2 for i in range(2)]
            samples = audit(run,FROZEN,[50],.5,delta)
            counts = {k:v[-1] for k,v in samples.items()}
            assert all(low < t < high for t in counts.values())
            assert (low > .70) == (delta == .0001)
            print(json.dumps(dict(common_scale=sweep["scale_range"],mean_T=[low,high],
                                  status=[o["result"]["status"] for o in results],samples=counts)))

        # Check a specific failing shared scale at higher spectral resolution.
        coupled = dict(case,method="taylor",scale_range=[1.001,1.001],max_intervals=384,
                       tolerance=.0001,channels=[dict(angle_deg=50,polarization=p,weight=1)
                                                for p in ("s","p")])
        del coupled["angle_deg"]
        thick = run(coupled)["result"]
        low,high = thick["mean_T"]
        assert low < counts["thick"] < high < .70
        print(json.dumps(dict(thick_50_deg=thick["mean_T"],status=thick["status"],
                              transmitted_e_s=thick["transmitted_e_s"])))


        # Uniform 531-533 nm incident power, p channel only. No detector weights.
        pump = dict(task="bandbound",method="taylor",angle_deg=50,polarization="p",
                    stack=coating(FROZEN),range_nm=[531,533],scale_range=[.999,1.001],
                    tolerance=.0001,max_intervals=64)
        bounds = {q:run(dict(pump,quantity=q))["result"]["mean_"+q] for q in "RTA"}
        split = [run(dict(pump,quantity="A",layer_span=span))["result"]["mean_A"]
                 for span in ([0,4],[4,16])]
        assert split[0][0] > split[1][1]
        angle = math.radians(50)
        flux = 1.52**2*math.cos(angle)/math.sqrt(1.52**2-math.sin(angle)**2)
        for D in (.999,1,1.001):
            pairs = [characteristic(531+(j+.5)/64,50,"p",[x*D for x in FROZEN])
                     for j in range(128)]
            R = sum(abs(r)**2 for r,t in pairs)/128
            T = flux*sum(abs(t)**2 for r,t in pairs)/128
            crossing = sum(characteristic(531+(j+.5)/64,50,"p",[x*D for x in FROZEN],cut=4)
                           for j in range(128))/128
            assert split[0][0] <= 1-R-crossing <= split[0][1]
            assert split[1][0] <= crossing-T <= split[1][1]
            for key,value in zip("RTA",(R,T,1-R-T)):
                assert bounds[key][0] <= value <= bounds[key][1]
        assert bounds["R"][1] < .8 and bounds["A"][1] < 1-bounds["T"][1]
        print(json.dumps(dict(pump_fraction=bounds,front4_rest=split,absorbed_uW_at_1mW=[1000*a for a in bounds["A"]])))

        for half in (.1,.3):
            limits = [50-half,50+half]
            parts = [run(dict(pump,quantity="A",angle_range_deg=limits,
                              layer_span=span))["result"]["mean_A"] for span in ([0,4],[4,16])]
            assert (parts[0][0]>parts[1][1]) == (half==.1)
            print(json.dumps(dict(angle_range_deg=limits,front4_rest=parts)))

        # Hypothetical optical-constant budgets, not errors from the publication.
        for radius in (1e-5,5e-5):
            budget = dict(source="synthetic absolute budgets",radii_nk=[[radius,radius]]*16)
            parts = [run(dict(pump,quantity="A",index_error=budget,max_intervals=48,
                              layer_span=span))["result"]["mean_A"] for span in ([0,4],[4,16])]
            assert (parts[0][0]>parts[1][1]) == (radius==1e-5)
            print(json.dumps(dict(index_radius=radius,front4_rest=parts)))
