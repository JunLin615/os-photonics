"""Two hypothetical identities for one unknown coating. No measured inputs."""
from pathlib import Path
from tempfile import TemporaryDirectory

from os_photonics import solve
from os_photonics.coating_files import run
from os_photonics.deposition import design_candidate, import_batch, site_map


def hypothesis(root, name, index, thickness, edge):
    nk, sites = root / (name+"-nk.csv"), root / (name+"-sites.csv")
    nk.write_text(f"material_id,wavelength_nm,n,k\nH,500,{index},0\nH,700,{index},0\n")
    sites.write_text("site,x_mm,y_mm,weight,layer,material_id,thickness_nm\n"
                     f"center,0,0,1,0,H,{thickness}\nedge,1,0,1,0,H,{edge}\n")
    spec = dict(source="synthetic", batch=name, instrument="ideal", kind="synthetic",
                layers=[dict(material_id="H", thickness_nm=thickness, bounds_nm=[50,250])],
                conditions=dict(substrate_n=1))
    return import_batch(spec, nk, sites)


def request(root):
    jobs = [hypothesis(root,"A",2,150,75), hypothesis(root,"B",1.5,200,200)]
    designs = [design_candidate(q) for q in jobs]
    maps = {q["provenance"]["batch"]: site_map(q) for q in jobs}
    sample = dict(wavelength_nm=600, angle_deg=0, polarization="s")
    target = dict(id="reference", quantity="T", direction="max", limit=.95, weight=1,
                  reduction="mean", samples=[dict(sample,weight=1)])
    design = dict(task="design", source="synthetic", candidates=designs, targets=[target])
    files, specimens = [], []
    for site, split, value in [("center","fit",0), ("edge","holdout",.36)]:
        path = root / (site+".csv")
        path.write_text(f"wavelength,angle_deg,polarization,R,sigma_R\n600,0,s,{value},.01\n")
        files.append(dict(path=path, quantity="R", kind="synthetic", specimen=site,
                          source="synthetic Airy", instrument="ideal", split=split,
                          wavelength_unit="nm", power_unit="fraction"))
        specimens.append(dict(id=site, site=site, source="synthetic", use_product=True))
    receiver = dict(source="synthetic", max_fit_chi2=1, max_holdout_chi2=4,
                    calibration=dict(specimens=specimens,delta_chi2=1),
                    bands=[dict(id="return", quantity="R", min=.15, rays=[
                        dict(sample, site=name, power_W=.5) for name in ("center","edge")])])
    return dict(design=design, receiver=receiver, files=files, site_maps=maps)


if __name__ == "__main__":
    with TemporaryDirectory() as root:
        job = request(Path(root))
        report = run(**job)
        job["site_maps"]["B"]["points"][1]["x_mm"] = 2
        try:
            run(**job)
        except ValueError as exc:
            assert "coordinates" in str(exc)
        else:
            raise AssertionError("inconsistent site coordinates")
    assert solve(report["batch"]["input"]) == report["batch"]
    products = report["batch"]["result"]["products"]
    assert len(products) == 2
    for product in products:
        watts = product["bands"][0]["known_R_W"]
        first = product["index"] == 0
        assert abs(watts - (.18 if first else 0)) < 1e-12
        assert product["fit"] == "pass"
        assert product["holdout"] == product["status"] == ("pass" if first else "fail")
        print(product["id"], product["fit"], product["holdout"], watts)
