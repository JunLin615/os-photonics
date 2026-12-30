from math import pi, isclose
from os_photonics.top_remainder import bounds

case = dict(length_m=1., conductivity_W_mK=1., total_W=1., cells=16)
assert not any(bounds(**case, mode=[0,0]).values())
for n in (4, 16, 128):
    for mode in ((1,0), (1,1), (n-1,n-1)):
        a = bounds(**dict(case, cells=n), mode=mode)
        q = pi*sum(i*i for i in mode)**.5
        assert isclose(a["deposition_K"], q**3/(27*n**4), rel_tol=1e-12)
        assert max(a["deposition_K"], a["stencil_K"]) <= a["combined_K"]
        assert a == bounds(**dict(case, cells=n), mode=mode[::-1])
for key, bad in (("length_m",0), ("conductivity_W_mK",-1), ("cells",2), ("total_W",float("nan"))):
    try:
        bounds(**dict(case, **{key: bad}), mode=(0,0))
    except ValueError:
        continue
    raise AssertionError
