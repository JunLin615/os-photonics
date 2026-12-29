"""Reference triangle weights for a finite area, without a mesh integrator."""
import json
import math

from os_photonics import solve
from os_physics import solve as physics

request = solve({"task": "examples"})["pupilheat"]
request.update(origin_m=[2e-7, 2e-7, 0], footprints=True, diagonal='02')
request["device"].update(dx_nm=400, dy_nm=400, ex=[[[0, 0]]*4],
                         ey=[[[a*1e6, 0] for a in (2.6, 2.8, 1.4, 1.2)]])
length, width = 1.6e-6, 4e-7
nodes = [[0, 0, 0], [length, 0, 0], [length, width, 0], [0, width, 0]]
# Receiver normals point out of the plate, opposite the incident +z.
mesh = dict(kind="transfer", operation="footprints", mesh_frame="bench",
            nodes_m=nodes, triangles=[[0, 2, 1], [0, 3, 2]], tolerance_m=1e-12)


def weight(x, y, dx, dy):
    """Mean of min(u,v)=u−max(u−v,0) over the normalized source rectangle."""
    a, b = (x-dx/2)/length, (x+dx/2)/length
    c, d = (y-dy/2)/width, (y+dy/2)/width

    def cube(z):
        return max(z, 0)**3

    positive = (cube(b-c)-cube(a-c)-cube(b-d)+cube(a-d))/(6*(b-a)*(d-c))
    return (a+b)/2-positive


errors = []
for resolution in (1, 2, 4, 8):
    result = solve(dict(request, subdivisions=resolution))["result"]
    heat = result["heat"]
    dx, dy = (math.hypot(*v) for v in heat["cell_edges_m"])
    transfer = physics(dict(mesh, **heat))
    p = transfer["nodal_power_W"]
    assert not transfer["uncovered_indices"]
    assert abs(transfer["balance_error_W"]) < 1e-15
    assert abs(sum(p)-heat["total_W"]) < 1e-15
    expected = sum(q*weight(x, y, dx, dy)
                   for q, (x, y, _) in zip(heat["power_W"], heat["points_m"]))
    assert abs(p[2]-expected) < 1e-15
    direct = result["continuous"]
    ref = direct["nodal_power_W"][2]
    assert abs(ref-.00037855475312870325)<1e-15
    assert abs(sum(direct["nodal_power_W"])-heat["total_W"])<1e-15
    errors.append(abs(p[2]-ref))
    print(json.dumps(dict(subdivisions=resolution, node2_W=p[2],continuous_W=ref,bias_W=p[2]-ref,
                          weight_error_W=p[2]-expected, total_W=sum(p))))

assert all(a>b for a,b in zip(errors,errors[1:]))

# Move the central node away from both symmetry planes.
mesh_uv = dict(vertices=[[0,0],[1,0],[1,1],[0,1],[.4,.6]],
               triangles=[[0,1,4],[1,2,4],[2,3,4],[3,0,4]])
del request["diagonal"]
request["receiver_uv"] = mesh_uv
errors = []
for resolution in (1,4,8):
    r = solve(dict(request,subdivisions=resolution))["result"]
    direct = r["continuous"]
    assert direct["status"] == "mapped"
    actual = physics(dict(mesh, nodes_m=direct["nodes_m"],triangles=direct["triangles"],**r["heat"]))
    assert not actual["uncovered_indices"]
    bias = actual["nodal_power_W"][4]-direct["nodal_power_W"][4]
    errors.append(abs(bias))
    print(json.dumps(dict(center_W=direct["nodal_power_W"][4],subdivisions=resolution,bias_W=bias)))
assert errors[2]<errors[1]<errors[0]
mesh_uv["triangles"].pop()
partial = solve(request)["result"]["continuous"]
assert partial["status"] == "incomplete" and abs(partial["covered_area"]-.8)<1e-12
assert .000402<partial["unmapped_W"]<.000403
print(json.dumps(dict(unmapped_W=partial["unmapped_W"],area=partial["covered_area"])))


# Four equal links between the interior point and bath corners.
power = direct["nodal_power_W"]
thermal = physics(dict(kind="thermal",power_W=power,fixed_K={str(i):300 for i in range(4)},
                       links=[[4,i,.0001] for i in range(4)]))
assert abs(sum(thermal["sink_W"])-sum(power))<1e-12
rise = [t-300 for t in thermal["temperature_K"]]
assert abs(rise[4]-power[4]/.0004)<1e-9
mean = sum(w*t for w,t in zip(power,rise))/sum(power)
z = [t-mean for t in rise]
lumped = sum(w*t*t for w,t in zip(power,z))
correction = sum(w*(z[i]-z[j])**2 for i,j,w in direct["edge_products_W"])
quadratic = sum(w*t*t for w,t in zip(direct["diagonal_W"],z))
quadratic += 2*sum(w*z[i]*z[j] for i,j,w in direct["edge_products_W"])
assert abs(lumped-correction-quadratic)<1e-15
std = math.sqrt(quadratic/sum(power))
assert .3224<std<.3225 and .4794<mean<.4795
print(json.dumps(dict(weighted_mean_rise_K=mean,weighted_std_K=std,
                      lumped_std_K=math.sqrt(lumped/sum(power)))))


mesh_uv["triangles"].append([3,0,4])
cut = dict(source="synthetic OS Physics links, prescribed linear face interpolation",
           temperature_K=thermal["temperature_K"],limit_K=300.65,error_K=.05)
hot = solve(dict(request,thermal_cut=cut))["result"]["thermal_cut"]
for key,delta in zip(("lower","nominal","upper"),(-.05,0,.05)):
    # Similar triangles centered at the interior node.
    assert abs(hot[key]["area"]-(1-(.65-delta)/rise[4])**2)<1e-12
assert .0004337<hot["nominal"]["power_W"]<.0004339
assert hot["lower"]["power_W"]<hot["nominal"]["power_W"]<hot["upper"]["power_W"]
print(json.dumps(dict(thermal_cut=hot,total_W=sum(power))))


# Prescribed OPD on a separate normalized probe pupil, uniform illumination.
probe = solve(dict(task="phaseface",receiver_uv=mesh_uv,source="synthetic 200 nm/K",
                   wavelength_nm=633,opd_nm=[200*t for t in rise],
                   orders=[[0,0],[1,0],[-1,0],[0,1],[0,-1]]))["result"]
a = 2*math.pi*200*rise[4]/633
re,im = probe["modes"][0]["amplitude"]
assert abs(re-2*(1-math.cos(a))/a**2)<1e-12
assert abs(im-2*(a-math.sin(a))/a**2)<1e-12
print(json.dumps(dict(probe_zero=probe["modes"][0],remaining=probe["unselected_power"])))
