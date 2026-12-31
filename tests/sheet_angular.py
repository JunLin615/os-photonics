"""Matched propagating and evanescent waves, then an independent patterned TE solve."""
import numpy as np
from os_photonics.sheet_heat import angular

frame = dict(origin_nm=[12,3,9],u=[0,1,0],v=[0,0,1])
z = 376.730313
N = 7
x = np.arange(N)
def pairs(a):
    return np.stack([a.real,a.imag],axis=-1).tolist()

def plane(order,axis):
    e = np.zeros((2,1,N),complex)
    e[axis,0] = np.exp(2j*np.pi*x*order/N)
    return dict(dx_nm=100,dy_nm=130,wavelength_nm=420,ex=pairs(e[0]),ey=pairs(e[1]),field_unit_v_m=1)

sheet = dict(source="synthetic",kind="synthetic",wavelength_nm=420,admittance_S=[2/z,0],heat_fraction=.6)
args = dict(frame=frame,sheet=sheet,tolerance_V_m=1e-12,max_iterations=50)
for order in (0,1,2):
    q = np.sqrt(1-(order*.6)**2+0j)
    for axis,a in enumerate((1/q,q)):
        front = plane(order,axis)
        r = angular(front=front,**args)
        expected = N*100*130*1e-18/z*abs(a/(a+1))**2
        np.testing.assert_allclose([r["flux_drop_W"],r["absorbed_W"],r["heat"]["total_W"]/.6],
                                   expected,rtol=1e-12,atol=0)
        assert r["evanescent_bins"]==4
        assert np.isclose(angular(front=front,back=front,**args)["absorbed_W"]/expected,4)
# A strip varying along x preserves TE. Assemble its scalar admittance in real space.
conductance = np.array([0,1,2,3,0,1,1])/z
sheet["admittance_S"] = pairs(conductance[None])
m = np.arange(-3,4)
F = np.exp(-2j*np.pi*np.outer(m,x)/N)
Y = F.conj().T@np.diag(np.sqrt(1-(.6*m)**2+0j)/z)@F/N
drive = np.exp(2j*np.pi*x/N)
E = np.linalg.solve(2*Y+np.diag(conductance),2*Y@drive)
front = plane(1,1)
r = angular(front=front,**args)
expected = .5e-18*100*130*conductance*abs(E)**2
print(r["absorbed_W"],r["flux_drop_W"],r["residual_V_m"])
np.testing.assert_allclose(r["pixel_absorbed_W"][0],expected,rtol=1e-11,atol=0)
np.testing.assert_allclose(r["pixel_flux_drop_W"][0],expected,rtol=1e-11,atol=1e-29)
assert angular(front=front,**dict(args,max_iterations=1))["heat"] is None
