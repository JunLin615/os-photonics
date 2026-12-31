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
