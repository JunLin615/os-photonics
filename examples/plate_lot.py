"""Synthetic two-sided plate. All CSVs are local and disposable."""
from collections import Counter
from math import cos, pi
from pathlib import Path
from tempfile import TemporaryDirectory

from os_photonics import solve
from os_photonics.coating_files import run
from os_photonics.deposition import import_batch, site_map


def airy(wavelength, thickness):
    """Air to glass through one lossless H film, normal incidence."""
    n = {500: 2.1, 600: 2., 700: 1.9}[wavelength]
    a, b = (1-n)/(1+n), (n-1.5)/(n+1.5)
    beat = 2*a*b*cos(4*pi*n*thickness/wavelength)
    return (a*a+b*b+beat)/(1+(a*b)**2+beat)


def plate(wavelength, front, rear):
    f, r = airy(wavelength, front), airy(wavelength, rear)
    return 1 - (1-f)*(1-r)/(1-f*r)


def study(root):
    # Nominal setup before optimization. Transfer the measured *increments*
    # to every trial as an explicit synthetic process assumption.
    path = root / "map.csv"
    path.write_text("site,x_mm,y_mm,weight,layer,material_id,thickness_nm\n"
                    "center,0,0,1,0,H,70\ncenter,0,0,1,1,H,80\n"
                    "edge,1,0,1,0,H,65\nedge,1,0,1,1,H,75\n")
    def high(d):
        return dict(material_id="H", thickness_nm=d, bounds_nm=[50,100])
    optics = dict(substrate_thickness_nm=1e6, substrate_n=1.5, coherence=0)
    spec = dict(kind="synthetic", source="synthetic offsets", batch="A", instrument="ideal",
                layers=[high(70)], back_layers=[high(80)], conditions=optics)
    batch = import_batch(spec, Path(__file__).with_name("constants.csv"), path)
    stack = dict(optics, layers=batch["layers"], back_layers=batch["back_layers"])
    ray = dict(polarization="s", angle_deg=0)
    targets = [dict(id="return", quantity="R", reduction="worst", direction="max",
                    limit=.32, weight=1, samples=[dict(ray,wavelength_nm=600,weight=1)])]
    design = dict(task="refine", source="synthetic", stack=stack, targets=targets,
                  scenarios=[dict(id="thin",material_relative={"H":-.02}),
                             dict(id="thick",material_relative={"H":.02})],
                  quantum_nm=.5, max_evaluations=40, exchange=dict(
                      layer_radius_nm=[.5,.5], rounds=2, corner_audit=True))
    # Separate synthetic observations from a hypothetical 75/75 nm part.
    files = []
    for name, split, w, value in [("glass","fit",500,airy(500,75)),
                                  ("part","holdout",700,plate(700,70,70))]:
        path = root / (name+".csv")
        path.write_text("wavelength,angle_deg,polarization,R,sigma_R\n"
                        f"{w},0,s,{value},0.002\n")
        files.append(dict(path=path, source="synthetic Airy", kind="synthetic",
                          specimen=name, instrument="ideal", quantity="R", split=split,
                          wavelength_unit="nm", power_unit="fraction"))
    specimens = [dict(id="glass",source="front witness",substrate_n=1.5,
                      layers=[dict(index=0,scale=1)]),
                 dict(id="part",source="finished edge",use_product=True,site="edge")]
    def rays(w):
        return [dict(ray,site=site,wavelength_nm=w,power_W=p)
                for site,p in [("center",.25),("edge",.75)]]
    receiver = dict(source="synthetic receiver", calibration=dict(
        specimens=specimens, site_map=site_map(batch), delta_chi2=4),
        max_fit_chi2=4, max_holdout_chi2=4, bands=[
            dict(id="return",quantity="R",min=.32,rays=rays(600)),
            dict(id="signal",quantity="T",min=.64,rays=rays(500))])
    return run(design=design, receiver=receiver, files=files)


with TemporaryDirectory() as root:
    report = study(Path(root))
design = report["design"]["result"]
lots = design["products"]
assert len(lots) == 15
replay = solve(dict(task="design", source="replay", candidates=lots,
                    targets=report["design"]["input"]["targets"]))["result"]
for lot, original, trial in zip(lots, design["training"]["cases"], replay["evaluated"]):
    assert original["metrics"] == trial["cases"][0]["metrics"]
    assert lot["meets_limits"] == trial["meets_limits"]
products = report["batch"]["result"]["products"]
for product in products:
    s = product["model"]
    f, r = s["layers"][0]["thickness_nm"], s["back_layers"][0]["thickness_nm"]
    for band, w in zip(product["bands"], [600, 500]):
        expected = .25*plate(w,f,r) + .75*plate(w,f-5,r-5)
        assert abs(band["known_R_W"] - expected) < 1e-12
        assert abs(band["known_T_W"] - (1-expected)) < 1e-12
print(len(lots), len(products), Counter(x["status"] for x in report["checks"]))
assert len(products) == 9 and all(p["failed"] == ["signal"] for p in products)
assert all(p["fit"] == p["holdout"] == "pass" for p in products)
for band in report["batch"]["result"]["ranges"]:
    print(band["id"], band["fraction"])
