"""Synthetic native LC model to a verified Optics project and finite sensor."""
import hashlib
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import os_optics_lc as lc
from os_optics_lc.engine import to_modulator_model, device_plane_field
from os_photonics import lc_exchange, aperture_path


def native(root, beams=("G",), tilted=False, model=None, reflectance=.84):
    os.environ["OPENSCI_CATALOG_DIR"] = str(root/"catalog")
    from os_optics.local import run_optical_project
    from os_optics.results import load_run

    pattern = np.array([[0,1,2,3],[2,0,2,1],[1,3,0,3]],dtype=np.int16)
    material = lc.Material(n_o=lc.Cauchy(1.48,.004),n_e=lc.Cauchy(1.60,.012),
                           k11_pn=14.,k33_pn=16.,eps_par=3.5,eps_perp=7.5)
    cell = lc.Cell(material,gap_um=3.,mode="VA",pretilt_deg=88.,incident_index=1.,
                   alignment_azimuth_deg=30,mirror_reflectance=reflectance)
    model = model or to_modulator_model(cell,lc.DriveMap.linear(4,0.,5.),[532.],pixel_count=(4,3),
                               pitch_mm=(.008,.006),fill_factor=.81,coupling="include")
    np.save(root/"p.npy",pattern)
    digest = hashlib.sha256((root/"p.npy").read_bytes()).hexdigest()
    def pose(z,flip=False):
        return dict(position_mm=[0.,0.,z],quaternion_wxyz=[0.,1.,0.,0.] if flip else [1.,0.,0.,0.])
    light = dict(instance_id="G",optical_role="source",nominal_pose=pose(10.,True),
                 custom_part=dict(custom_part_key="green",description="Synthetic Gaussian"),
                 source_model=dict(model_kind="GAUSSIAN_BEAM",wavelength_nm=532.,power_w=.001,
                    waist_radius_mm=.05,waist_position_mm=10.,m2=1.,
                    polarization=dict(kind="LINEAR",angle_deg=0.)))
    other = dict(light,instance_id="H",source_model=dict(light["source_model"],power_w=.002,
                 polarization=dict(kind="LINEAR",angle_deg=90.)))
    if tilted:
        for item,a in zip([light,other],[.05,-.04]):
            item["nominal_pose"]=dict(position_mm=[-10*np.tan(a),0.,10.],
                                     quaternion_wxyz=[0.,np.cos(a/2),0.,np.sin(a/2)])
    lights = [item for item in (light,other) if item["instance_id"] in beams]
    panel = dict(instance_id="LC",optical_role="other_optical",nominal_pose=pose(0.),
                 optical_model_id="device",custom_part=dict(custom_part_key="panel",description="Synthetic LC"),
                 modulator_pattern=dict(kind="FILE",content="LEVELS",file_name="p.npy",sha256=digest))
    frame = dict(origin="REFLECTING_FACE_CENTER",optical_axis="+Z",nominal_propagation="REFLECTED_ABOUT_+Z",
                 reference_axis="FACE_NORMAL",symmetry="NONE")
    project = dict(schema="opensci.project",project_schema_version="2.0",environment=dict(pressure_pa="0"),
                   components=[*lights,panel],targets=[],observations=[dict(observation_id="out",
                   pose=pose(12.),aperture=dict(shape="circle",radius_mm=1.))],
                   optical_models=[dict(model_id="device",display_name="Synthetic LC",model=model,frame=frame)])
    path = root/"model.json"
    path.write_text(json.dumps(project))
    run_optical_project(path,output_dir=root/"run")
    result = load_run(root/"run",verify=True)
    assert not result.integrity_problems
    doc = result.modulator_field("LC",dict(output=dict(kind="DEVICE_PLANE"))).model_dump(mode="json")
    return doc,model,pattern


with TemporaryDirectory() as temp:
    doc,model,pattern = native(Path(temp))

args = dict(source="synthetic native LC panel",pitch_mm=[.008,.006],fill_factor=.81,
            normal_incidence=True)
record = json.loads(json.dumps(lc_exchange.device_plane(doc,**args)))
plane = record["emitter"]["plane"]
assert plane["active_nm"]==[7200,5400]
def gaussian(x,y):
    return np.exp(-(x*x+y*y)/.05**2)[...,None]*[1,0]
reference = device_plane_field(model,pattern,gaussian,532.).field[::-1]
actual = np.stack([np.asarray(plane[k]) @ [1,1j] for k in ("ex","ey")],axis=-1)
scale = np.vdot(reference,actual)/np.vdot(reference,reference)
error = np.linalg.norm(actual-scale*reference)/np.linalg.norm(actual)
print(error,record["delivered_W"])
print("Gaussian centre comparison", "pass" if error<1e-7 else "unresolved", "limit",1e-7)
# Compare polarization independently of local illumination magnitude.
cross = actual[...,0]*reference[...,1]-actual[...,1]*reference[...,0]
assert np.max(abs(cross)/np.linalg.norm(actual,axis=-1)/np.linalg.norm(reference,axis=-1))<1e-7
assert np.isclose(np.sum(abs(actual)**2)*plane["field_unit_v_m"]**2*7200*5400*1e-18/
                  (2*376.730313),record["delivered_W"],atol=1e-16,rtol=1e-13)
def step_for(n):
    step = dict(shape=[1,1],dx_nm=500,dy_nm=500,subcells=n,
                frame=dict(origin_nm=[10000,0,2e6],u=[1,0,0],v=[0,1,0]),
                detector=dict(shape=[1,1],center_nm=[0,0],pitch_nm=[5000,5000],samples_per_axis=1))
    return step

def read(n):
    return aperture_path.solve(**record["emitter"],steps=[step_for(n)])["steps"][0]["detector"]["active_W"]
print(read(4),read(8))

with TemporaryDirectory() as temp:
    pair,_,_ = native(Path(temp),("G","H"))
with TemporaryDirectory() as temp:
    second,_,_ = native(Path(temp),("H",))

from os_photonics import aperture_camera
def camera(document,**options):
    receipt = lc_exchange.device_modes(document,steps=[step_for(8)],**dict(args,**options))
    result = aperture_camera.solve(source=args["source"],modes=receipt["modes"],
                                   calibration=dict(wavelength_nm=532.),observations=None)
    assert result["status"]=="covered"
    return receipt["delivered_W"],result["signed_active_W"]

combined = camera(pair)
separate = np.add(camera(doc),camera(second))
print("two native beams, delivered and received W",combined,separate)
assert np.allclose(combined,separate,rtol=1e-9,atol=0)

tilted = []
for beams in (("G","H"),("G",),("H",)):
    with TemporaryDirectory() as temp:
        doc,_,_ = native(Path(temp),beams,tilted=True)
    tilted.append(camera(doc,normal_incidence=False))
print("oblique delivered and received W",tilted)
assert np.allclose(tilted[0],np.add(*tilted[1:]),rtol=1e-9,atol=0)

# Keep the original lossy runs. The coupled Berreman contract cannot
# represent resonant overshoot relative to the declared .84 reflector.
with TemporaryDirectory() as temp:
    baseline,_,_ = native(Path(temp),("G","H"),tilted=True,reflectance=1.)
fixed = camera(baseline,normal_incidence=False)
print("ideal mirror fixed table",fixed)

def rerun(label,model):
    with TemporaryDirectory() as temp:
        single,_,_ = native(Path(temp),(label.split("#")[0],),tilted=True,model=model)
    independent.append(camera(single,normal_incidence=False))
    return single

independent = []
material = lc.Material(n_o=lc.Cauchy(1.48,.004),n_e=lc.Cauchy(1.60,.012),
                       k11_pn=14.,k33_pn=16.,eps_par=3.5,eps_perp=7.5)
cell = lc.Cell(material,gap_um=3.,mode="VA",pretilt_deg=88.,incident_index=1.,
               alignment_azimuth_deg=30,mirror_reflectance=1.)
response = lc_exchange.angular_modes(baseline,cell=cell,drive=lc.DriveMap.linear(4,0.,5.),
    rerun=rerun,steps=[step_for(8)],**{k:v for k,v in args.items() if k!="normal_incidence"})
camera_out = aperture_camera.solve(source=args["source"],modes=response["modes"],
                                   calibration=dict(wavelength_nm=532.),observations=None)
actual = response["delivered_W"],camera_out["signed_active_W"]
print("angle-specific Berreman delivered and received W",actual)
assert np.allclose(actual,np.add(*independent),rtol=1e-11,atol=0)
assert abs(actual[1]-fixed[1])>1e-12
for row in response["beams"]:
    sign = 1 if row["label"]=="G#0" else -1
    assert row["azimuth_deg"]==(0 if sign==1 else 180)
    assert abs(np.radians(row["polar_deg"])-(.05 if sign==1 else .04))<1e-10
