"""Separate the effect of membrane and finite thickness mechanics on sidebands."""
import numpy as np
from os_photonics.guided_pump import compare, example
from os_photonics.guided_projection import projected_return


def run():
    data = example()
    pump = compare(**dict(data, coarse=dict(bins=16, slices=8, order=16, quadrature=4)))
    assert 300+pump["peak_rise_K"][1] <= 310

    def value(ratio, model, fine=False):
        n, order, size = (32, 144, 18) if fine else (16, 96, 12)
        bins = pump["absorbed_fractions"][str(n)]
        cap = dict(data["cap"], slices=n, thickness_m=101e-9, source_fractions=[v/sum(bins) for v in bins])
        patch = dict(data["material"], thermal_cap=cap, size_m=data["size_m"], pump_m=data["pump_m"],
                     orders=[order]*2, frequency_Hz=ratio*float(np.sqrt(1e3))/4e-4)
        if model:
            patch["mechanical_cap"] = dict(E_Pa=8e6, nu=.21, density_kg_m3=3300., mass_per_s=1.5e4,
                                           approximation=model)
        layer = dict(data["coating"]["layers"][0], thickness_nm=101./n, expansion_per_K=0.)
        r = projected_return(patch=patch, probe_m=data["probe_m"], bath_K=300., quadrature=size,
                             heat_W=pump["heat_W"], force_N=data["force_N"],
                             coating=dict(data["coating"], layers=[layer]*n))["corrected"]
        return np.array([[r[s][k] for k in ("total", "support", "coating")] for s in ("positive", "negative")])

    for ratio in (.95, .99, 1.75, 3.03):
        ref = value(ratio, "finite")
        changes = value(ratio, "finite", True)-ref
        resolved = abs(changes) <= .005*abs(ref)+1e-9
        print(ratio, "finite", ref, "changes", changes)
        row = [resolved]
        for model in ("sheet", None):
            delta = value(ratio, model)-ref
            print(model, "minus finite", delta)
            row.append(resolved & (abs(delta) <= .01*abs(ref)+1e-9))
        yield row


if __name__ == "__main__":
    print("counts", np.array(list(run())).sum(axis=(0, 2)))
