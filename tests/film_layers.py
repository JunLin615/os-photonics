"""Replay a manufacturing box and a violating process point independently."""
from itertools import product
from os_photonics import solve
from os_photonics.film_accept import check

band = dict(id="run",angle_deg=20,angle_range_deg=[19,21],range_nm=[599,601],
            scale_range=[.999,1.001],layer_errors_nm=[[-1,2],[-2,1]],polarization="p")
for n,q,limit in [(2,"R",[0,.5]),([2,.15],"A",[.03,.55])]:
    stack = dict(substrate_n=1.52,layers=[dict(n=n,thickness_nm=70,bounds_nm=[45,95]),
                                         dict(n=1.4,thickness_nm=105)])
    def job(w,a,f,e):
        layers = [dict(l,thickness_nm=f*l["thickness_nm"]+v) for l,v in zip(stack["layers"],e)]
        return dict(stack,task="film",wavelength_nm=w,angle_deg=a,polarization="p",layers=layers)
    out = check(stack,quantity=q,limits=limit,**band)
    print(q,out["status"],out["outer"],out["intervals"])
    assert out["status"]=="pass"
    corners = product(band["range_nm"],band["angle_range_deg"],band["scale_range"],
                      product(*band["layer_errors_nm"]))
    for row in solve([job(*args) for args in corners]):
        assert out["outer"][0]<=row["result"][q]<=out["outer"][1]
    mid = solve(job(600,20,1,[.5,-.5]))["result"][q]
    for budget,status in [(1,"unresolved"),(128,"fail")]:
        result = check(stack,quantity=q,limits=[mid-.001,mid+.001],max_intervals=budget,**band)
        assert result["status"]==status
        if status=="fail":
            value = solve(job(result["wavelength_nm"],result["angle_deg"],result["scale"],
                              result["layer_errors_nm"]))["result"][q]
            assert abs(result["value"]-value)<1e-12 and abs(value-mid)>.001
            print(mid,value,result["layer_errors_nm"])
        else:
            assert result["unresolved_boxes"][0]["layer_errors_nm"]==band["layer_errors_nm"]
    for bad in ([],[[0,0]],[[0,25],[0,0]],[[0,0],[-106,0]]):
        try:
            check(stack,quantity=q,limits=limit,**dict(band,layer_errors_nm=bad))
        except ValueError:
            continue
        raise AssertionError(bad)
