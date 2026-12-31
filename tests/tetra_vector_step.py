"""Independent PEC TE10 step, signed quadrature, reversal and reactive decay."""
import json
import math
import subprocess
import sys
import numpy as np
from os_photonics import tetra_mesh, tetra_vector as tv


def spec(nx, ny, width=750, n=1.5, offset=0, evanescent_count=5):
    mesh = tetra_mesh.box(axes_nm=[[offset+i*width/nx for i in range(nx+1)],
                                   [i*325/ny for i in range(ny+1)],[0,10]],
                          regions=[[["glass"] for j in range(ny)] for i in range(nx)])
    return dict(mesh=mesh,boundary="zmin",frequency_Hz=200.e12,
                n=dict(glass=n),count=5,evanescent_count=evanescent_count)


def pairs(x):
    return np.array(x)@[1,1j]


def flux(field):
    xy = np.asarray(field["vertices_nm"])[field["triangles"]]
    area = abs(np.linalg.det(xy[:,1:]-xy[:,:1]))*5.e-19
    def mid(key):
        v = pairs(field[key])
        return (v+np.roll(v,1,axis=1))/2
    return area @ np.cross(mid("E_V_m"),mid("H_A_m").conj())[:,:,2].mean(axis=1)/2


# Coaxial single-mode PEC guides. TE10 admittance is proportional to neff.
indices = np.sqrt(np.array([1.5,1.2])**2-(299792458/200.e12/1500.e-9)**2)
reflection = (indices[0]-indices[1])/sum(indices)
errors = []
for nx,ny in [(6,2),(10,4)]:
    left = tv.modes(**spec(nx,ny))
    plain = tv.modes(**spec(nx+2,ny+1))
    glass = tv.modes(**spec(nx+2,ny+1,n=1.2))
    through = tv.junction(left=left,right=plain)
    step = tv.junction(left=left,right=glass)
    s = pairs(step["S"])
    errors.append([abs(pairs(through["S"])[0,0]),abs(s[0,0]-reflection)])
    assert abs(abs(s[0,1])-math.sqrt(1-reflection**2)) < .01
    print("TE10 grids", nx,ny, s[0,0], reflection, errors[-1])
assert np.all(np.array(errors[1]) < np.array(errors[0])) and max(errors[1]) < .008

identical = tv.junction(left=left,right=left)
np.testing.assert_allclose(pairs(identical["S"]),[[0,1],[1,0]],atol=1.e-10)
assert max(identical["common_E_jump_L2_V"]) < 1.e-8
assert max(identical["common_H_jump_L2_A"]) < 1.e-10

# Aperture change with both sides driven. No assumption of a common grid.
right = tv.modes(**spec(12,5,900))
step = tv.junction(left=left,right=right)
s = pairs(step["S"])
rev = tv.junction(left=right,right=left)
np.testing.assert_allclose(s,pairs(rev["S"])[::-1,::-1],rtol=0,atol=1.e-12)
np.testing.assert_allclose(s,s.T,atol=1.e-12)
np.testing.assert_allclose(s.conj().T@s,np.eye(2),atol=1.e-12)
assert max(step["flux_gram_error"]) < 1.e-9
assert math.isclose(step["common_nm2"],750*325)
assert np.max(abs(pairs(step["outgoing_left"])[1:])) > .05
drive = [[1,.2],[0,.4]]
expected = abs(pairs(drive)[0])**2-abs((s@pairs(drive))[0])**2
for d in (0, 411):
    for basis,side in [(left,"left"),(right,"right")]:
        field = tv.trace(basis=basis,side=side,scattering=step,
                         incident_sqrt_W=drive,distance_nm=d)
        print("step",side,d,flux(field),expected)
        assert abs(flux(field).real-expected) < 1.e-9

# Below-cutoff lead, one reactive mode. Compare the TE decay rate
# independently of the calculated reflection phase.
stop = tv.modes(**spec(8,4,410,evanescent_count=1))
blocked = tv.junction(left=left,right=stop)
assert blocked["channel_counts"] == [1,0]
assert abs(abs(pairs(blocked["S"])[0,0])-1.) < 1.e-10
def reactive(d):
    f = tv.trace(basis=stop, side="right", scattering=blocked,
                 incident_sqrt_W=[[1,0]],distance_nm=d)
    power = flux(f)
    assert abs(power.real) < 1.e-10 and power.imag < 0
    return power.imag
ratio = reactive(100)/reactive(0)
alpha = math.sqrt((math.pi/410)**2-(1.5*2*math.pi*200.e12*1.e-9/299792458)**2)
print("evanescent reactive flux ratio",ratio,math.exp(-200*alpha))
assert abs(ratio-math.exp(-200*alpha)) < .01
for invalid in [
        lambda: tv.trace(basis=plain,side="left",scattering=step,incident_sqrt_W=drive),
        lambda: tv.junction(left=left,right=tv.modes(**spec(6,2,offset=50))),
        lambda: tv.junction(left=left,right=dict(right,frequency_Hz=1.)),
        lambda: tv.modes(**spec(6,2,evanescent_count=-1))]:
    with np.testing.assert_raises(ValueError):
        invalid()

q = spec(6,2,evanescent_count=0)
request = json.dumps(dict(left=q,right=q)).encode()
result = subprocess.check_output([sys.executable,"-BI","-m","os_photonics.tetra_vector",
                                  "--junction"],input=request)
np.testing.assert_allclose(pairs(json.loads(result)["S"]),[[0,1],[1,0]],atol=1.e-10)

# Reverse the cutoff step, then use different numbers of open channels
# and different trace counts to check the row permutation.
reverse_stop = tv.junction(left=stop, right=left)
np.testing.assert_allclose(reverse_stop["S"],blocked["S"],atol=1.e-11)
wide = tv.modes(**spec(12,4,1250,evanescent_count=7))
mixed = tv.junction(left=wide,right=left)
assert mixed["channel_counts"] == [2,1]
assert mixed["reciprocity_error"] < 1.e-10 and mixed["unitarity_error"] < 1.e-10
a = [[.4,.5],[1,-.3],[-.2,.7]]
f = tv.trace(basis=wide,side="left",scattering=mixed,incident_sqrt_W=a,distance_nm=5)
g = tv.trace(basis=left,side="right",scattering=mixed,incident_sqrt_W=a,distance_nm=5)
assert abs(flux(f).real-flux(g).real) < 1.e-9
