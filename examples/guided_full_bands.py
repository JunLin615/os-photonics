"""All-order strip feedback to a continuous signed optical receiver."""
import numpy as np
from guided_smooth import setup
from os_photonics.guided_cycle import example
from os_photonics.guided_full_bands import full_bands


if __name__ == "__main__":
    data = example()
    for ratio in (.1, .5, .3):
        probes = [dict(modes=m, midpoints=8*m, strips=(.35, 4/m)) for m in (1024, 4096)]
        if ratio == .3:
            probes = probes[-1:]
        result = full_bands(**setup(ratio, 16, 3), modes=1024, phases=64, order=12, degree=8,
                            steps=200, tolerance_K=1e-10, expansion=24576, strip=2.,
                            radius_K=1e-5, corrections=1, depth_degree=24, probes=probes,
                            coating=data["coating"], mechanics=data["mechanics"],
                            samples=128, orders=[1, -1, 2, -2])
        print(ratio, result["status"], flush=True)
        for p, v in zip(probes, result.get("probes", [])):
            print(p, v, flush=True)
            if v["status"] != "bounded":
                continue
            field = v["local"]["field"]
            error = v["local"]["error"][:, None, None]
            limit = .01*abs(field)+1e-11
            print("local", v["local"]["error"], (error <= limit).sum(axis=2))
            delta = abs(v["common"]["field"]-field)
            margin = error+v["common"]["error"][:, None, None]
            print("common passes", (delta+margin <= limit).sum(axis=2),
                  "excluded", (delta-margin > limit).sum(axis=2), flush=True)
            for name, alternative in v["local_alternatives"].items():
                margin = alternative+v["common_alternatives"][name]
                print(name, alternative, "passes", (alternative[:, None, None] <= limit).sum(axis=2),
                      "excluded", (delta-margin[:, None, None] > limit).sum(axis=2), flush=True)
            error = v["local_projection"]["error"]
            margin = error+v["common_projection"]["error"]
            print("projected passes", error <= limit, "excluded", delta-margin > limit, flush=True)
            error = v["local_temperature"]["error"]
            margin = error+v["common_temperature"]["error"]
            print("temperature passes", error <= limit, "excluded", delta-margin > limit, flush=True)
