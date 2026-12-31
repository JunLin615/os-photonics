"""Read-only OS Optics two-mirror network and a shared three-window return."""
import numpy as np
from os_photonics import space_field


def pairs(x):
    return np.stack((x.real, x.imag), axis=-1).tolist()


from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot, ValidationRequest
from os_optics.local.network import export_request_network
lam = 299792458e9/194e12
project = ProjectSnapshot(components=(b.laser("A", wavelength_nm=lam,waist_radius_mm=.5,
    position=(0,0,20),direction=(1,0,0),power_W=.001),
    b.mirror_for_reflection("M", position=(50,0,20),d_in=(1,0,0),d_out=(0,1,0)),
    b.mirror_for_reflection("N", position=(50,50,20),d_in=(0,1,0),d_out=(1,0,0))),
    observations=(b.observation_plane("D",position=(100,50,20),normal=(1,0,0),radius_mm=10.),))
net = export_request_network(ValidationRequest(project=project))
launch = np.array([[1,0,0],[0,1,0]])
link = dict(document=net.model_dump(mode="json",by_alias=True),
            columns=list(net.transfer_matrix.columns), rows=list(net.transfer_matrix.rows),
            frequency_Hz="194e12", launch=pairs(launch), collect=pairs(.6*launch.T))
network = dict(link=link, tolerance_nm=1e-7, channels=["source","near","far"])
case = dict(space_field.example(), network=network, wavelength_nm=lam, returns=None)
out = space_field.solve(**case)
t = np.sqrt(.8)*250000/(1j*10000*lam)*np.exp(2j*np.pi*10000/lam)
r = .6*np.exp(2j*np.pi*150e6/lam)
np.testing.assert_allclose(np.array(out["emitted"])@[1,1j],
                           np.array([1,r*t,0])/(1-r*r*t*t), atol=2e-11)
print(net.contract_hash, out["net_drive_W"], out["residual_sqrt_W"])

# Import four native poses, with a local offset and an observation reversal.
import json
import subprocess
import sys

bench = ProjectSnapshot(components=(
    b.laser("A", wavelength_nm=1000, position=(0,0,20), direction=(1,0,0)),
    b.npbs("B", position=(.01,0,20), normal=(1,0,0))),
    observations=(b.observation_plane("D",position=(.02,0,20),normal=(1,0,0)),
                  b.observation_plane("E",position=(.03,0,20),normal=(1,0,0))))
pupil = dict(pitch_nm=500, modes=pairs(np.array([[[[1,0]]]])))
d = dict(pupil, anchor=["observation","D"], local_axes=np.diag([1,-1,-1]).tolist())
split = np.kron([[1j,1],[1,1j]],np.eye(2))/np.sqrt(2)
geometry = dict(windows=[dict(pupil,anchor=["component","A"]),d,
                         dict(d,anchor=["observation","E"],offset_mm=[0,0,.01])],
                screens=[dict(anchor=["component","B"],shape=[1,1],pitch_nm=500,
                              scattering=pairs(split))])
poses = space_field.register(project=bench, **geometry)
np.testing.assert_allclose(poses["windows"][2]["center_nm"],[40000,0,20e6])
np.testing.assert_allclose(np.array(poses["screens"][0]["axes"])[:,2],[1,0,0],atol=1e-14)
args = dict(wavelength_nm=1000, drive=[[1,0],[0,0],[0,0]])
expected = space_field.solve(**args, **poses)
np.testing.assert_allclose(np.array(expected["received"])@[1,1j],
                           -.025**2*np.array([1j,1,0])/np.sqrt(2), atol=1e-14)
geometry["screens"][0]["scattering"] = "npbs"
with np.testing.assert_raises(ValueError):
    space_field.register(project=bench, wavelength_nm=99, **geometry)
request = dict(**args, **geometry, project=bench.model_dump(mode="json",by_alias=True))
actual = subprocess.check_output([sys.executable,"-I","-m","os_photonics.space_field"],
                                 input=json.dumps(request), text=True)
response = json.loads(actual)
np.testing.assert_allclose(response["received"], expected["received"], atol=1e-14)
np.testing.assert_allclose(response["screens"][0]["outgoing_W"], [0.0003125]*2)
print("native splitter", expected["screens"][0],expected["uncaptured_W"])

# A real posed PBS. Project x incidence into its local frame. Launch equal
# s and p (quadrature). The two branches carry equal powers, even though
# the collected powers beyond this finite sampled patch need not agree.
pbs = b.pbs("B", position=(.01,0,20), normal=(.8,.6,0))
project = ProjectSnapshot(components=(bench.components[0],pbs), observations=bench.observations)
chief = pbs.pose.to_pose().rotation.T@np.array([1,0,0])
patch = dict(geometry["screens"][0], scattering="splitter", chief_local=chief.tolist())
raw = dict(anchor=["component","A"], shape=[1,1], pitch_nm=500)
drive = pairs(np.array([[[1,1j]]])/np.sqrt(2))
oblique = dict(project=project.model_dump(mode="json", by_alias=True), wavelength_nm=1000,
               windows=[raw,d,geometry["windows"][2]], screens=[patch], iteration={},
               illumination=[drive,None,None], drive=[[0,0],[0,0]], samples=True)
report = json.loads(subprocess.check_output([sys.executable,"-I","-m","os_photonics.space_field"],
                    input=json.dumps(oblique), text=True))
assert report["status"] == "solved" and report["windows"][2]["intercepted_W"] == 0
np.testing.assert_allclose(report["screens"][0]["outgoing_W"], [.8*.025**2/2]*2)
assert abs(report["screen_deficit_W"]) < 1e-15
print("oblique native PBS", report["screens"][0]["outgoing_W"])
# Different transported s axes on adjacent pixels.
registered = space_field.register(project=project,windows=[], wavelength_nm=1000,
    screens=[dict(patch,shape=[2,1],chief_local=[[[.6,0,.8],[0,.6,.8]]])])
op = np.array(registered["screens"][0]["scattering"])@[1,1j]
np.testing.assert_allclose(op[0,:,:2,:2], [np.diag([0,1j]),np.diag([1j,0])], atol=1e-14)
with np.testing.assert_raises(ValueError):
    space_field.register(project=project,windows=[], wavelength_nm=1000,
                         screens=[dict(patch,chief_local=[0,0,1])])

# Native bilinear power table plus wavelength-tabulated physical p phase.
# Use explicit pi-shifted reflected p and a dispersive common phase.
import copy
data = copy.deepcopy(oblique["project"])
interaction = data["components"][1]["surfaces"][0]["interaction"]
interaction["coating"] = dict(kind="tabulated", wavelength_nm=[900,1100], aoi_deg=[10,50],
    reflectance_s=[[.1,.3],[.3,.5]], reflectance_p=[[.5,.7],[.7,.9]],
    transmittance_s=[[.9,.7],[.7,.5]], transmittance_p=[[.5,.3],[.3,.1]])
p = np.pi
interaction["phases"] = dict(wavelength_nm=[900,1100], reflection_s_rad=[p/2,p/2+.2],
    reflection_p_rad=[-p/2,-p/2+.2], transmission_s_rad=[0,.2], transmission_p_rad=[0,.2])
ray = dict(patch,chief_local=[.5,0,np.sqrt(.75)])
cal = space_field.register(project=data,windows=[],wavelength_nm=1000,screens=[ray])
m = np.array(cal["screens"][0]["scattering"])@[1,1j]
np.testing.assert_allclose(m[:2,:2], 1j*np.exp(.1j)*np.diag(np.sqrt([.7,.3])), atol=1e-14)
with np.testing.assert_raises(ValueError):
    space_field.register(project=data,windows=[],wavelength_nm=1000,
                         screens=[dict(ray,chief_local=[.8,0,.6])])
joint = space_field.solve(**case, iteration={})
np.testing.assert_allclose(joint["received"], out["received"], atol=1e-12)
