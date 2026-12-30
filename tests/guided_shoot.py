"""Static shooting against an Airy formula and a hot collocation solution."""
from os_photonics.guided_cycle import example
from os_photonics.guided_shoot import shoot
from os_photonics.guided_depth_index import depth_index


def check():
    import cmath

    data = example()
    spec = dict(thermal=data["thermal"], pump=data["pump"], incident_W=.6, bath_K=data["bath_K"])
    pump = dict(data["pump"], dn_dK=0., dk_dK=0.)
    options = dict(steps=256, residual_limit=1e-11)
    cold = shoot(**dict(spec, pump=pump), **options)
    n, rear = complex(*pump["n"]), pump["substrate_n"]
    r = (1-n)/(1+n)
    phase = cmath.exp(2j*cmath.pi*n*pump["thickness_nm"]/pump["wavelength_nm"])
    f = (n-rear)/(n+rear)
    reflection = (r+f*phase**2)/(1+r*f*phase**2)
    transmission = (1+r)*(1+f)*phase/(1+r*f*phase**2)
    assert cold["status"] == "computed"
    assert abs(cold["reflection"]-reflection) < 1e-8
    assert abs(cold["absorbed_W"]-.6*(1-abs(reflection)**2-rear*abs(transmission)**2)) < 1e-9

    low = shoot(**spec, **dict(options, steps=128))
    high = shoot(**spec, **options)
    other = depth_index(**spec, nodes=33, max_nodes=2049, tolerance=1e-9)
    assert low["status"] == high["status"] == other["status"] == "computed"
    assert abs(high["absorbed_W"]-other["absorbed_W"]) < 1e-9 < abs(high["absorbed_W"]-low["absorbed_W"])
    assert abs(high["top_K"]-other["top_K"]) <= 1e-6
    assert abs(high["reflection"]-(other["electric"][0]-1)) <= 1e-8
    clipped = shoot(**dict(spec, incident_W=.66), **options)
    assert clipped["status"] == "unresolved_range" and "top_K" not in clipped


if __name__ == "__main__":
    check()
