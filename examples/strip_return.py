"""Finite lateral escape on synthetic D510, with an independent uniform limit."""
from os_photonics import session
from os_photonics.strip_return import propagate


def detector(run, plate, panels):
    from math import sqrt
    weights,side = [],[]
    for w,a,p,eta,left in [(532,50,"p",.8,1),(650,40,"s",.4,.5),(800,45,"p",.2,0)]:
        layers = [dict(n=n+(.0001*(550-w) if w<550 else .02*(550-w)/350),
                       thickness_nm=510/4/sqrt(n*n-.5)) for n in (2.15,1.45)*8]
        pair = dict(weight=.5,center_nm=700000,gamma=[1,0],radius=1) if w==650 else None
        result = propagate(source="synthetic strip",run=run,layers=layers,partner=pair,
                           substrate_n=1.52,thickness_nm=plate,polarization=p,
                           edge_nm=[-1e6,1e6],center_nm=700000 if left==0 else -700000,
                           waist_nm=300000,angle_deg=a,wavelength_nm=w,slope_per_mm=.01,panels=panels)
        assert abs(result["quadrature_error"])<1e-6
        assert abs(result["balance_error"])<1e-11
        side.append(result["ports"]["side"]["diagonal"] if pair else result["side"])
        weights.append(result["T"]*w*eta)
        if pair:
            band = result["ports"]["T"]
            assert band["range"][0]<=result["T"]<=band["range"][1]
    def share(t):
        return weights[0]/(weights[0]+650*.4*t+weights[2])
    interval = [share(t) for t in reversed(band["range"])]
    same = weights[0]/sum(weights)
    expected = .10089136 if plate==500000 else .10532581
    # Fixed arm amplitudes instead of fixed total power. The full
    # incident line gains the overlap, so its weight must change too.
    from math import exp
    unscaled = share(band["value"]*(1+exp(-.5*(14/3)**2)))
    assert abs(unscaled-(.10089039 if plate==500000 else .10532482))<1e-7
    assert abs(same-expected)<1e-7 and interval[0]>.08
    print("Paired illumination",plate,same,interval)
    return share(band['diagonal']),side


if __name__=="__main__":
    with session() as run:
        for p in ("s","p"):
            case = dict(source="synthetic",layers=[dict(n=2.,thickness_nm=100.)],
                        wavelength_nm=532.,angle_deg=45.,polarization=p,substrate_n=1.52,
                        thickness_nm=500000.,waist_nm=300000.,center_nm=0.)
            wide = propagate(**case,edge_nm=[-4e6,4e6],panels=4,run=run)
            stack = {k:case[k] for k in ["layers","wavelength_nm","angle_deg","polarization","substrate_n"]}
            stack.update(substrate_thickness_nm=case["thickness_nm"],coherence=1.)
            ref = run(dict(task="walkoff",source="synthetic",stack=stack,
                           waist_nm=case["waist_nm"]))["result"]
            for key,name in [("R","reflection"),("T","transmission")]:
                assert abs(wide[key]-ref[name]["total"])<1e-9
            narrow = propagate(**case,edge_nm=[-1e5,1e5],run=run)
            assert narrow["T"]==0 and narrow["side"]>0
            assert abs(narrow["R"]+narrow["side"]+narrow["missed"]-1)<1e-10
            # Overlapping inputs in a slit narrower than one hop.
            # For a uniform coating, side flux is local T times the
            # analytic intercepted fraction at either phase endpoint.
            from math import erf, exp, sqrt
            pair = dict(weight=.5,center_nm=240000,gamma=[0,1],radius=1)
            mixture = propagate(**case,partner=pair,edge_nm=[-1e5,1e5],run=run)
            def clipped(center):
                return sum(erf(sqrt(2)*(1e5+s*center)/3e5) for s in (-1,1))/2
            overlap = exp(-.5*.8**2)
            t = narrow["side"]/clipped(0)
            exact = sorted(t*((clipped(0)+clipped(240000))/2+sign*overlap*clipped(120000))/
                           (1+sign*overlap) for sign in (-1,1))
            assert max(abs(a-b) for a,b in zip(exact,mixture["ports"]["side"]["range"]))<1e-10
        for plate in (500000,500100):
            coarse,_ = detector(run,plate,2)
            fine,side = detector(run,plate,4)
            assert abs(coarse-fine)<1e-6
            expected = .10111176485 if plate==500000 else .10520009281
            assert abs(fine-expected)<1e-8
            print("Finite return",plate,coarse,fine,side)

        # Loss at the coating comes from fields at both local ports.
        for pol in ("s","p"):
            layers = [dict(n=[2.05,.09],thickness_nm=96.),
                      dict(n=[1.45,.05],thickness_nm=185.)]
            args = dict(source="synthetic absorbing strip",layers=layers,
                        substrate_n=1.52,wavelength_nm=532.,angle_deg=45.,polarization=pol)
            stack = dict(args,substrate_thickness_nm=250000.,coherence=1.)
            ref = run(dict(task="walkoff",source="synthetic",stack=stack,
                           waist_nm=300000.))["result"]
            beam = dict(args,run=run,layer_absorption=True,thickness_nm=250000.,
                        waist_nm=300000.,center_nm=0.)
            wide = propagate(**beam,edge_nm=[-3e6,3e6])
            assert abs(wide["A"]-ref["residual"])<1e-8
            assert abs(wide["balance_error"])<1e-10
            narrow = propagate(**beam,edge_nm=[-50000,50000])
            single = run(dict(args,task="filmports"))["result"]["layer_W_m"]
            for layer,rate in zip(narrow["absorption_by_layer"],single):
                assert abs(layer["value"]-rate*(1-narrow["missed"]))<1e-10
            partner = dict(center_nm=265000.,weight=.4,gamma=[.3,.4],radius=1)
            mixed = propagate(**beam,edge_nm=[-500000,500000],partner=partner,slope_per_mm=.01)
            assert abs(mixed["balance_error"])<1e-10
            assert mixed["side"]>0 and mixed["A"]>0
            for layer in mixed["absorption_by_layer"]:
                assert 0<=layer["range"][0]<=layer["value"]<=layer["range"][1]
            print("Strip heat",pol,wide["A"],mixed["A"],mixed["side"],mixed["ports"]["A"]["range"])
