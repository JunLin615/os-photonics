"""Crossed cell partitions with an analytic power overlap."""
from os_photonics import port_metric
import numpy as np

def pairs(a):
    return np.stack([a.real,a.imag],axis=-1).tolist()

def sample(freq,x,y,phase,weights=None):
    m = (len(x)-1)*(len(y)-1)
    field = np.ones(m) if weights is None else np.asarray(weights)
    zero = field*0
    def trace(sign):
        return pairs(np.array([[field*phase**sign,zero,zero,sign*field*phase**sign/300]]).transpose(0,2,1))
    face = dict(channels=["a"],edges_m=[x,y],incident=trace(-1),outgoing=trace(1))
    return dict(frequency_Hz=str(freq),faces=[face],S=pairs(np.array([[.4/phase**2]])))

base = sample(1,[0,1,4],[0,2],1.)
other = sample(2,[0,2,4],[0,.5,2],1j)
args = dict(channels=["a"],source="synthetic",phase="exp(-iwt)",power_unit="W",
            reference_planes_nm=[0],gain_tolerance=0,max_condition=2,cross_tolerance=1e-10,
            impedance_ohm=300,min_overlap=.999,max_relative_error=1e-9,cell_grids=True)
report = port_metric.track(samples=[base,other],**args)
assert report["solved"]==2
assert report["samples"][1]["registration"][0]["intersection_cells"]==6
np.testing.assert_allclose(report["samples"][1]["S"],[[[.4,0]]],atol=1e-13)
a = sample(1,[0,1,4],[0,2],1.,[1,0])
b = sample(2,[0,2,4],[0,.5,2],1j,[1,0,1,0])
loss = port_metric.track(samples=[a,b,dict(base,frequency_Hz="3")],**args)
check = loss["samples"][1]["registration"][0]
print(check)
np.testing.assert_allclose(check["minimum_cosine"],1/np.sqrt(2))
np.testing.assert_allclose(check["relative_error"],np.sqrt(2-np.sqrt(2)))
assert loss["solved"]==1
with np.testing.assert_raises(ValueError):
    port_metric.track(samples=[base,sample(2,[0,3],[0,2],1)],**args)
