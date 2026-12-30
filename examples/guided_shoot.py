"""Compare rear shooting and collocation on independent depth grids."""
from os_photonics.guided_cycle import example
from os_photonics.guided_shoot import shoot
from os_photonics.guided_depth_index import depth_index


def compare(power):
    data = example()
    spec = dict(thermal=data["thermal"], pump=data["pump"], incident_W=power, bath_K=data["bath_K"])
    rows = [depth_index(**spec, nodes=n, tolerance=tol, max_nodes=2049)
            for n, tol in ((17, 1e-6), (33, 1e-9))]
    rows += [shoot(**spec, steps=m, residual_limit=1e-11) for m in (128, 256)]
    rows.append(depth_index(**spec, nodes=65, tolerance=1e-10, max_nodes=4097))
    rows.append(shoot(**spec, steps=512, residual_limit=1e-11))
    print("W", power)
    for r in rows:
        if "electric" in r:
            r["reflection"] = r["electric"][0]-1
        print(r["status"], r.get("residual"), r.get("top_K"), r.get("absorbed_W"), r.get("reflection"))
    for i, j, name in [(0, 1, "original"), (2, 3, "shooting"), (3, 1, "cross"),
                       (1, 4, "fine collocation"), (3, 5, "fine shooting"), (4, 5, "fine cross")]:
        a, b = rows[i], rows[j]
        if a["status"] != "computed" or b["status"] != "computed":
            print(name, "unresolved")
            continue
        dt, dp, dr = [abs(a[key]-b[key]) for key in ("top_K", "absorbed_W", "reflection")]
        print(name, "K W reflection", dt, dp, dr, "pass", dt <= 1e-6 and dp <= 1e-9
              and (name == "original" or dr <= 1e-8))


if __name__ == "__main__":
    for power in (.04, .2, .6, .62, .64, .66, .68, .8):
        compare(power)
