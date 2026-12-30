"""Synthetic receiver run. Keep the physical product fixed across both bands."""
from os_photonics import solve
from robust_dichroic import candidate
from witness_system import observation


def line(w, power):
    return dict(wavelength_nm=w, angle_deg=45, polarization="s", power_W=power)


def run():
    changes = (-.01, 0, .01)
    lots = [dict(id=f"H{h:+.2f}L{low:+.2f}", material_relative=dict(H=h, L=low))
            for h in changes for low in changes if h or low]
    target = dict(id="leak", direction="min", weight=1, quantity="T", limit=.15,
                  reduction="worst", samples=[dict(wavelength_nm=532, angle_deg=a,
                                                   polarization=p, weight=1)
                                              for a in (40, 45, 50) for p in ("s", "p")])
    design = solve(dict(task="design", source="synthetic H/L process",
                        candidates=[candidate(500)], scenarios=lots, export_cases=True,
                        allowed_materials=["H", "L"], targets=[target]))["result"]
    witness = dict(id="H", source="synthetic", substrate_n=1.46,
                   layers=[dict(index=0, scale=.95)])
    product = dict(id="part", source="synthetic", substrate_n=1.52,
                   layers=[dict(index=i, scale=1) for i in range(16)])
    observations = [observation(witness, "fit", 800, 0, "s"),
                    observation(product, "holdout", 532, 50, "p")]
    bands = [dict(id="pump", quantity="T", max=.042, rays=[line(532, 1)]),
             dict(id="signal", quantity="T", min=.70,
                  rays=[dict(line(w, .125), polarization="unpolarized")
                        for w in range(550, 901, 50)])]
    report = solve(dict(task="coating_batch", source="synthetic 45 degree receiver",
                        candidates=design["products"], bands=bands, max_holdout_chi2=4,
                        calibration=dict(specimens=[witness, product], delta_chi2=1,
                                         observations=observations)))["result"]
    assert len(design["products"]) == 9 and len(report["products"]) == 3
    assert report["status"] == "mixed"
    assert [design["products"][p["index"]]["condition"] for p in report["products"]
            if p["status"] == "pass"] == ["H+0.00L-0.01"]
    for row in report["products"]:
        lot = design["products"][row["index"]]
        assert (lot["condition"] == "nominal") == (row["holdout"] == "pass")
        print(lot["condition"], row["holdout"], row["status"],
              [b["known_T_W"] for b in row["bands"]])


if __name__ == "__main__":
    run()
