"""Synthetic film depth bounds and an independent one-dimensional heat balance."""
import json

from os_photonics import session
from os_photonics.depth import depth_bounds
from os_physics import solve as physics
from oxide_refine import coating, FROZEN

# Synthetic homogeneous thermal surrogate. Optical layer zero faces +z.
width, k, sink = 100e-6, 1., 300.
area = width**2
incident = .001
scale = [.999,1.001]
case = dict(task="bandbound",method="taylor",quantity="A",angle_deg=50,polarization="p",
            stack=coating(FROZEN),range_nm=[531,533],scale_range=scale,
            max_intervals=64,tolerance=.0001)


def mapped(row, n):
    dz = row["height_m"]/n
    watts = [0.]*n
    for z,p in zip(row["z_m"],row["power_W"]):
        watts[min(n-1,int(z/dz))] += p
    grid = dict(frame="bench",origin_m=[0.,0.,0.],shape=[1,1,n],spacing_m=[width,width,dz],
                generation_W_m3=[w/(area*dz) for w in watts],k_W_mK=k,
                faces={"z-":{"temperature_K":sink}})
    response = physics(dict(kind="thermal",grid=grid))
    assert abs(sum(response["environment_W"])/row["total_W"]-1)<1e-7
    moment = sum(w*(i+.5)*dz for i,w in enumerate(watts))
    rise = response["temperature_K"][-1]-sink
    error = (moment-row["moment_W_m"])/(area*k)
    assert abs(rise-moment/(area*k))<1e-8
    assert abs(error)<=.500001*dz*row["total_W"]/(area*k)
    return dict(cells=n,rise_K=rise,bias_K=error)


with session() as run:
    def watts(q):
        return [incident*x for x in run(q)["result"]["mean_A"]]

    total = watts(case)
    spans = [(0,4),(4,16)]
    parts = [watts(dict(case,layer_span=s)) for s in spans]
    lengths = [sum(FROZEN[a:b])*.25e-9 for a,b in spans]
    bound = depth_bounds(lengths,parts,total,scale)
    coarse = depth_bounds([sum(lengths)],[total],total,scale)
    assert coarse["moment_W_m"][0] < bound["moment_W_m"][0]
    assert bound["moment_W_m"][1] < coarse["moment_W_m"][1]
    # Additional overlapping spans from the same specimen. They are
    # simultaneous inequalities on powers, never additional sources.
    segments = [(i,i+2) for i in range(0,16,2)]
    fine = [watts(dict(case,layer_span=s)) for s in segments]
    widths = [sum(FROZEN[a:b])*.25e-9 for a,b in segments]
    sums = [(0,2,parts[0]),(2,8,parts[1])]
    for a,b in [(1,5),(3,7),(0,6)]:
        sums.append((a,b,watts(dict(case,layer_span=[2*a,2*b]))))
    plain = depth_bounds(widths,fine,total,scale)
    joint = depth_bounds(widths,fine,total,scale,spans=sums)
    assert plain["moment_W_m"][0] <= joint["moment_W_m"][0]+1e-23
    assert plain["moment_W_m"][1] >= joint["moment_W_m"][1]-1e-23
    print(json.dumps({label:[m/(area*k) for m in row["moment_W_m"]]
                      for label,row in (("two_K",bound),("eight_K",plain),("joint_K",joint))}))
    for key in ("lower","upper"):
        loads = joint[key]["power_W"]
        for a,b,(low,high) in sums:
            assert low-1e-16 <= sum(loads[a:b]) <= high+1e-16
        mapped(joint[key],16)
        row = bound[key]
        print(json.dumps(dict(extreme=key,relaxed=row,rise_K=row["moment_W_m"]/(area*k),
                              mapping=[mapped(row,n) for n in (4,16)])))

# Both power constraints bind here. For total 3 and two layers of
# equal unit thickness the minimum puts two units at z=0, one at z=1.
assert depth_bounds([1,1],[[0,2],[0,2]],[3,3])["moment_W_m"] == [1,5]
try:
    depth_bounds([1],[[0,1]],[2,3])
except ValueError:
    pass
else:
    raise AssertionError("accepted incompatible segment powers")


# Independent enumeration for a small integer network.
from itertools import product
sums = [(0,2,[1,2]),(1,3,[3,4])]
trial = depth_bounds([1,1,1],[[0,3]]*3,[4,4],spans=sums)
moments = [2*a+b for a,b,c in product(range(4),repeat=3)
           if a+b+c==4 and 1<=a+b<=2 and 3<=b+c<=4]
assert trial["moment_W_m"] == [min(moments),max(moments)+4]
try:
    depth_bounds([1,1,1],[[0,3]]*3,[4,4],spans=[(0,2,[0,1]),(1,3,[0,1])])
except ValueError:
    pass
else:
    raise AssertionError("accepted incompatible overlaps")
