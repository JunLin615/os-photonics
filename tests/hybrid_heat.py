"""Local Joule integrals versus net flux for coherent launches and a displaced core."""
import json
from os_photonics.hybrid_facet import solve
from os_photonics.hybrid_heat import grid
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
for sector in ("Ex","both"):
    offset = [0,0] if sector == "Ex" else [60,20]
    layer = dict(guide=dict(p["left"],center_nm=offset),length_nm=500,k_core=.01,
                 shape=[3,2,3],nodes=10)
    result = solve(**dict(p,polarization=sector,terms=4,layers=[
        dict(guide=p["left"],length_nm=200),layer]))
    q = json.loads(json.dumps(result["fine"]))
    waves = [[1,0]]+[[0,0]]*(len(q["ports"])-2)+[[0,1]]
    out = grid(q,waves,index=1,heat_fraction=.4)
    assert abs(out["quadrature_delta_W"]) < 1e-10
    assert abs(out["grid"]["origin_m"][2]-200e-9) < 1e-20
    assert len(out["heat_W"]) == 18 and min(out["heat_W"]) > 0
    assert abs(sum(out["heat_W"])-.4*out["flux_loss_W"]) < 1e-10
    if sector == "Ex":
        assert abs(out["heat_W"][0]-out["heat_W"][2]) < 1e-12
    else:
        assert abs(out["heat_W"][0]-out["heat_W"][2]) > 1e-6
