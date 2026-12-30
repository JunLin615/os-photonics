"""Uniform steady illumination. Compare continuous and averaged feedback."""
from os_photonics.guided_feedback import operating_point
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_index import depth_index


def compare(power):
    data = example()
    args = dict(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"], incident_W=power)
    a, b = [depth_index(**args, nodes=n, tolerance=tol, max_nodes=2049)
            for n, tol in [(17, 1e-6), (33, 1e-9)]]
    print("W", power, [(r["status"], r["nodes"], r.get("top_K"), r.get("absorbed_W")) for r in (a, b)])
    resolved = a["status"] == b["status"] == "computed"
    if resolved:
        dt = abs(a["top_K"]-b["top_K"])
        dp = abs(a["absorbed_W"]-b["absorbed_W"])
        resolved = dt <= 1e-6 and dp <= 1e-9
        print("mesh delta K W", dt, dp, "resolved", resolved)
    for n in (1, 8, 16, 32, 128):
        row = operating_point(**dict(args, thermal=dict(args["thermal"], count=n)),
                              tolerance_K=1e-10, steps=200)
        print(n, row["status"])
        if resolved and row["status"] == "local":
            dt = row["top_K"]-b["top_K"]
            dp = power*sum(row["fractions"])-b["absorbed_W"]
            print("averaged minus continuous K W", dt, dp, abs(dt) <= 1e-5, abs(dp) <= 1e-7)


if __name__ == "__main__":
    for power in (.04, .2, .6):
        compare(power)
