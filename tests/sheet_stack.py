"""Independent TE block system, with explicit Fourier matrices for all sheet pairs."""
import numpy as np
from os_photonics.sheet_heat import stack

x = np.arange(7)
m = np.arange(-3,4)
F = np.exp(-2j*np.pi*np.outer(m,x)/7)
q = np.sqrt(1-(.6*m)**2+0j)
z = 376.730313
positions = [0,33,141]
ys = np.array([np.roll([0,1,2,3,0,1,1],i) for i in range(3)])*(1+.3j)/z
f = np.exp(2j*np.pi*x/7)
b = .4j*f**2

def matrix(d,scale=1):
    return F.conj().T@np.diag(np.exp(2j*np.pi*q*d/420)*scale)@F/7

A = np.eye(21)+np.block([[matrix(abs(i-j),z/(2*q))@np.diag(y)
                          for j,y in zip(positions,ys)] for i in positions])
rhs = np.concatenate([matrix(i)@f+matrix(141-i)@b for i in positions])
expected = np.linalg.solve(A,rhs).reshape(3,7)

def pairs(a):
    return np.stack([a.real,a.imag],axis=-1).tolist()

def plane(a):
    return dict(dx_nm=100,dy_nm=130,wavelength_nm=420,ex=pairs(0*a[None]),
                ey=pairs(a[None]),field_unit_v_m=1)

args = dict(front=plane(f),back=plane(b),frame=dict(origin_nm=[12,3,9],u=[0,1,0],v=[0,0,1]),
            sheets=[dict(source="strip",kind="synthetic",wavelength_nm=420,
                         admittance_S=pairs(y[None]),heat_fraction=.6) for y in ys],
            gaps_nm=[33,108],tolerance_V_m=1e-12,max_iterations=100)
r = stack(**args)
print(r["status"],r["absorbed_W"],r["flux_drop_W"],r["residual_V_m"])
assert r["status"]=="converged"
for item,d,e in zip(r["layers"],positions,expected):
    np.testing.assert_allclose(item["surface_E_V_m"][1][0],pairs(e),atol=1e-12,rtol=0)
    np.testing.assert_allclose(item["heat"]["points_m"][0],np.array([12+d,3,9])*1e-9,atol=0)
    np.testing.assert_allclose(item["flux_drop_W"],item["absorbed_W"],rtol=1e-11,atol=0)
assert all(a["heat"] is None for a in stack(**dict(args,max_iterations=1))["layers"])
