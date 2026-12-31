"""Replay a synthetic receiver archive and independently project its heat in OS Physics."""
import json
from math import dist, isclose, log
from pathlib import Path
from tempfile import TemporaryDirectory

from os_photonics import archive
from os_photonics.study import replay
from os_photonics.utilities import guide
from os_physics import solve as physics


def request():
    job = guide("coating_record")["example"]
    design, receiver = job["design"], job["receiver"]
    # A transparent matched layer leaves 4% reflection on the glass witness.
    # On the matched finished plate only the substrate attenuates.
    stack = dict(substrate_n=1, substrate_thickness_nm=1e6, coherence=0,
                 alpha_power_m_inv=1000*log(2), layers=[
                     dict(material_id="matched", n=1, thickness_nm=150, bounds_nm=[100,200])])
    design.update(allowed_materials=["matched"], candidates=[dict(id="plate",stack=stack)])
    design["targets"][0].update(limit=.49)
    job["files"][1]["text"] = "wavelength,angle_deg,polarization,R,sigma_R\n400,0,s,0,1\n"
    for f in job["files"]:
        f["source"] = "synthetic matched plate"
    calibration = receiver["calibration"]
    calibration["specimens"][1]["site"] = "edge"
    calibration["site_map"] = dict(source="synthetic",material_ids=["matched"],points=[
        dict(id="center",x_mm=0,y_mm=0,delta_nm=[0]),
        dict(id="edge",x_mm=1,y_mm=0,delta_nm=[10])])
    receiver["heat_frame"] = dict(source="synthetic matched plate",origin_m=[0,0,0],
                                  axes_bench=[[1,0,0],[0,1,0],[0,0,1]])
    rays = [dict(site=site,wavelength_nm=600,angle_deg=0,polarization="s",power_W=power)
            for site,power in [("center",.5),("edge",1.5)]]
    held = dict(source="synthetic monitor",kind="synthetic",raw_A=.51,tolerance_A=.005)
    receiver["bands"] = [dict(id="signal",quantity="T",min=.49,rays=rays,
                              detector=dict(min_A=.49,holdout=held))]
    job["detector_files"] = dict(signal=dict(
        source="synthetic",kind="synthetic",instrument="linear",dark_A=.01,saturation_A=1,
        text="wavelength_nm,angle_deg,polarization,reference_W,raw_A\n600,0,s,1,.51\n"))
    return dict(utility="coating_record",arguments=job)


def run():
    with TemporaryDirectory() as directory:
        path = Path(directory)/"receiver.zip"
        archive.write(path,[dict(id="plate", request=request())],source="synthetic")
        record = archive.read(path,"plate")
    assert replay(record,atol=0,rtol=0)["matches"]
    result = record["result"]
    assert result["checks"][0]["status"] == "pass"
    band = result["batch"]["result"]["products"][0]["bands"][0]
    assert isclose(band["detector"]["raw_A"][0],.51)
    heat = band["heat"]
    assert dist(heat["power_W"],[.25,.75]) < 1e-12
    # The two points lie on an edge with basis functions 1-x/L, x/L.
    mesh = dict(kind="transfer",operation="power",mesh_frame="bench",tolerance_m=1e-12,
                nodes_m=[[0,0,0],[.002,0,0],[0,.002,0]],triangles=[[0,1,2]])
    mapped = physics(dict(mesh,**heat))
    assert dist(mapped["nodal_power_W"],[.625,.375,0]) < 1e-12
    assert mapped["unmapped_W"] == 0 and mapped["max_distance_m"] < 1e-12
    # Move the receiving surface beyond tolerance. Keep missing heat explicit.
    mesh["nodes_m"] = [[x,y,1e-4] for x,y,z in mesh["nodes_m"]]
    missed = physics(dict(mesh,**heat))
    assert isclose(missed["unmapped_W"],1) and missed["mapped_W"] == 0
    return dict(checks=result["checks"],raw_A=band["detector"]["raw_A"],heat=heat,
                nodal_power_W=mapped["nodal_power_W"],off_plane_unmapped_W=missed["unmapped_W"])


if __name__ == "__main__":
    print(json.dumps(run()))
