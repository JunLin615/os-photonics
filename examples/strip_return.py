"""Finite lateral escape on synthetic D510, with an independent uniform limit."""
from os_photonics import session
from os_photonics.strip_return import propagate


def detector(run, plate, panels):
    from math import sqrt
    weights,side = [],[]
    for w,a,p,eta,left in [(532,50,"p",.8,1),(650,40,"s",.4,.5),(800,45,"p",.2,0)]:
        layers = [dict(n=n+(.0001*(550-w) if w<550 else .02*(550-w)/350),
                       thickness_nm=510/4/sqrt(n*n-.5)) for n in (2.15,1.45)*8]
        transmitted = escaped = 0.
        for power,x in [(left,-700000),(1-left,700000)]:
            if not power:
                continue
            result = propagate(source="synthetic strip",run=run,layers=layers,
                               substrate_n=1.52,thickness_nm=plate,polarization=p,
                               edge_nm=[-1e6,1e6],center_nm=x,waist_nm=300000,
                               angle_deg=a,wavelength_nm=w,slope_per_mm=.01,panels=panels)
            assert abs(result["quadrature_error"])<1e-6
            assert abs(result["balance_error"])<1e-11
            transmitted += power*result["T"]
            escaped += power*result["side"]
        side.append(escaped)
        weights.append(transmitted*w*eta)
    return weights[0]/sum(weights),side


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
        for plate in (500000,500100):
            coarse,_ = detector(run,plate,2)
            fine,side = detector(run,plate,4)
            assert abs(coarse-fine)<1e-6
            expected = .10111176485 if plate==500000 else .10520009281
            assert abs(fine-expected)<1e-8
            print("Finite return",plate,coarse,fine,side)
