from os_photonics.paired_fraction import solve

rows = [dict(A=.5, B=.6, error_A=0, error_B=0, split="fit"),
        dict(A=.25, B=.34, error_A=0, error_B=0, split="holdout")]
args = dict(source="synthetic", kind="synthetic", budget_source="exact", black=[0, 0],
            clear=[1, 1], ratio=[.5, 2], rows=rows)
r = solve(**args)
assert r["status"] == "excluded" and r["exact"] == ["1/3", "1/3"] and r["gap"] == "1/150"
rows[1]["error_B"] = .01
assert solve(**args)["status"] == "compatible"
rows[0]["B"] = .9
assert solve(**args)["status"] == "training_excluded"
