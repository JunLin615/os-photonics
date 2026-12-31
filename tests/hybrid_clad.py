"""Cladding complement by whole-plane orthogonality versus independent net flux."""
from os_photonics.hybrid_facet import solve
from os_photonics.hybrid_heat import grid
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
for sector in ("Ex","both"):
    tail = 1
    for pad in (0,1,3):
        layer = dict(guide=p["left"],length_nm=500,k_core=.01,k_clad=.002,
                     padding=[pad,pad],shape=[3,2,4],nodes=8)
        trial = solve(**dict(p,polarization=sector,terms=4,layers=[layer]))["fine"]
        waves = [[1,0]]+[[0,0]]*(len(trial["ports"])-2)+[[0,1]]
        loss = grid(trial,waves,index=0,heat_fraction=.5)
        assert abs(loss["quadrature_delta_W"]) < 1e-10
        assert 0 < loss["outside_W"] < tail
        tail = loss["outside_W"]
        if pad == 0:
            core = loss["region_W"]["core"]
            clad = tail
        assert abs(loss["region_W"]["core"]-core) < 1e-12
        assert abs(loss["region_W"]["clad"]+tail-clad) < 1e-12
        assert loss["regions"].count("core") == 24
