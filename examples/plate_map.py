"""Three synthetic spots on the same plate, using the exported full stack."""
import json
import sys
from os_photonics import solve


def scenario(stack, line, radius, bins):
    def reading(id_, w, angle, p):
        return dict(id=id_, split="probe", quantity="T", angle_deg=angle,
                    polarization=p, wavelength_nm=w)

    def hidden(x, obs):
        plate = dict(stack, **{k: [dict(l, thickness_nm=l["thickness_nm"]*(1+.0004*x))
                                    for l in stack[k]] for k in ("layers", "back_layers")})
        return dict(plate, **obs, task="backside")

    sites, rays, truth = [], [], []
    for i, x in enumerate((-10, 0, 10)):
        readings = [reading(f"{p}{i}", line, 40+5*i, p) for p in ("s", "p")]
        rays.extend(dict(id=o["id"], power_W=1/6) for o in readings)
        truth.extend(hidden(x, o) for o in readings)
        if i < 2:
            obs = reading(f"map{i}", 575 if not i else 590, 45, "s")
            value = solve(hidden(x, obs))["result"]["T"]
            readings.append(dict(obs, split="holdout" if i else "fit",
                                 value=value, abs_error=.002, radius_mm=.15))
        sites.append(dict(xy_mm=[x, 0], readings=readings))
    query = dict(task="uniformity", kind="synthetic", specimen="revised plate",
                 instrument="ideal scanner", source="synthetic spatial map",
                 stack=stack, layer_radius_nm=[radius]*37, scale_range=[.99, 1.01],
                 bins=bins, sites=sites, beam=dict(rays=rays), slope_per_mm=.0005)
    first = solve(query)["result"]
    extra = reading("map2", 575, 45, "s")
    sites[2]["readings"].append(dict(extra, value=solve(hidden(10, extra))["result"]["T"],
                                    split="fit", abs_error=.002, radius_mm=.15))
    second = solve(query)["result"]
    watts = sum(v["result"]["T"] for v in solve(truth))/6
    for report in (first, second):
        assert report["status"] == "possible"
        assert not report["sites"][1]["predictions"][-1]["excluded"]
        assert report["beam"]["selected_W"][0] <= watts <= report["beam"]["selected_W"][1]
        for site in report["sites"]:
            scale = 1+.0004*site["xy_mm"][0]
            assert any(l <= scale <= h for l, h in site["scale"])
    a, b = first["beam"], second["beam"]
    if line == 580:
        assert b["selected_W"][1] < a["selected_W"][1]-.04
    else:
        assert a["selected_W"][0] > a["independent_W"][0]+.002
    print(json.dumps(dict(map_nm=line, radius_nm=radius, bins=bins, actual_W=watts,
                          independent=a["independent_W"], one=a["selected_W"], two=b["selected_W"])))


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        plate = json.load(stream)["stack"]
    for w in (580, 780):
        scenario(plate, w, .005, 256)
        scenario(plate, w, .05, 256)
        scenario(plate, w, .05, 512)
