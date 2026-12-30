"""Separate synthetic layer heating and index errors on a steady branch."""
from os_photonics.guided_cycle import example
from os_photonics.guided_feedback import operating_point
from os_photonics.guided_depth_index import depth_index, layer_index


def compare(power):
    data = example()
    args = dict(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"], incident_W=power)
    coarse, fine = [depth_index(**args, nodes=n, tolerance=tol, max_nodes=2049)
                    for n, tol in [(17, 1e-6), (33, 1e-9)]]
    if (coarse["status"] != "computed" or fine["status"] != "computed"
            or abs(coarse["top_K"]-fine["top_K"]) > 1e-6
            or abs(coarse["absorbed_W"]-fine["absorbed_W"]) > 1e-9):
        print(power, "unresolved reference")
        return
    for n in (1, 8, 16, 32, 128):
        opt = dict(args, thermal=dict(args["thermal"], count=n), steps=200, tolerance_K=1e-10)
        uniform = operating_point(**opt)
        profiled = layer_index(**opt)
        if uniform["status"] != "local" or profiled["status"] != "computed":
            print(power, n, uniform["status"], profiled["status"])
            continue
        uniform["absorbed_W"] = power*sum(uniform["fractions"])
        for key, threshold in (("top_K", 1e-5), ("absorbed_W", 1e-7)):
            a, b, c = (float(row[key]) for row in (uniform, profiled, fine))
            scale = abs(a-b)+abs(b-c)
            print(power, n, key, "A-B B-C A-C", a-b, b-c, a-c,
                  "cancel", 1-abs(a-c)/scale if scale else None,
                  "passes B A", abs(b-c) <= threshold, abs(a-c) <= threshold)


if __name__ == "__main__":
    for power in (.04, .2):
        compare(power)
