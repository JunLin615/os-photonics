"""Average temperature sees depth lost by a centroid-preserving sheet."""
import json
from os_photonics import solve
from os_physics import solve as thermal

L = 40e-9
area = 2*L**2
k = 1.
ambient = 300.
device = dict(task="cubewave",wavelength_nm=532,pitch_nm=40,
              cells=[dict(ijk=[i,0,0],n=[1.8,.02]) for i in range(2)])
case = dict(task="voxelheat",device=device,source="synthetic uniform slab",
            irradiance_W_m2=1e6,origin_m=[0,0,0],sheet_z_m=0,
            axes_bench=[[1,0,0],[0,1,0],[0,0,1]])
result = solve(case)["result"]
assert result["status"] == "projected"
P = result["volume"]["total_W"]
sheet = sum(result["heat"]["power_W"])
assert abs(sheet/P-1)<1e-12
depth = result["projection"]["depth"]
assert depth["signed_W_m"]==0
bias = depth["second_W_m2"]/(2*k*area*L)
scale = P*L/(k*area)
assert abs(bias-scale/24)<1e-15


def response(watts):
    step = L/len(watts)
    grid = dict(frame='bench',origin_m=[-L/2]*3,shape=[1,1,len(watts)],spacing_m=[2*L,L,step],
                generation_W_m3=[p/(area*step) for p in watts],
                k_W_mK=k,faces={"z-":dict(temperature_K=ambient)})
    out = thermal(dict(kind="thermal",grid=grid))
    assert abs(sum(out["environment_W"])/P-1)<1e-5
    rise = [v-ambient for v in out["temperature_K"]]
    assert abs(rise[-1]-scale/2)<1e-9
    return sum(rise)/len(rise)


for n in (2,4,8,16):
    bulk = response([P/n]*n)
    surface = response([sheet/2 if i in (n//2-1,n//2) else 0 for i in range(n)])
    assert abs(surface-3*scale/8)<1e-9
    assert abs(bulk-scale*(1/3+1/(6*n*n)))<1e-9
    ratio = (surface-bulk)/bias
    assert abs(ratio-(1-4/n**2))<1e-4
    print(json.dumps(dict(depth_cells=n,absorbed_W=P,sheet_mean_K=surface,
                          bulk_mean_K=bulk,continuum_bias_K=bias,bias_fraction=ratio)))


# Tilt a single cube so its body diagonal follows the bench z-axis.
# The first and last third of its extent each contain a tetrahedron.
a,b,c = 2**-.5,6**-.5,3**-.5
optical = dict(case,device=dict(device,cells=device["cells"][:1]),
               axes_bench=[[a,b,c],[-a,b,c],[0,-2*b,c]])
del optical["sheet_z_m"]
grid = dict(frame="bench",origin_m=[-L,-L,-1.5*c*L],spacing_m=[2*L,2*L,c*L],shape=[1,1,3])
mapped = solve(dict(task="volumegrid",optical=optical,grid=grid,rotate=True,weights=True))["result"]
assert mapped["status"] == "mapped"
fractions = dict(mapped["transfer"][0])
assert all(abs(fractions[i]-v)<1e-11 for i,v in enumerate([1/6,2/3,1/6]))
out = thermal(dict(kind="thermal",grid=dict(mapped["grid"],k_W_mK=k,
                                           faces={"z-":dict(temperature_K=ambient)})))
expected = mapped["total_W"]*(1.5*c*L)/(4*L**2*k)
assert abs(sum(out["environment_W"])/mapped["total_W"]-1)<1e-5
assert abs(out["temperature_K"][-1]-ambient-expected)<1e-9
print(json.dumps(dict(tilted=fractions,top_rise_K=out["temperature_K"][-1]-ambient)))


corner = solve(dict(task="volumegrid",optical=optical,rotate=True,
                    grid=dict(grid,shape=[1,1,1])))["result"]
assert corner["grid"] is None and abs(corner["mapped_W"]/mapped["total_W"]-1/6)<1e-10
assert abs(corner["clipping_shift_m"][2]/L+.75*c)<1e-10
assert abs(corner["cell_shift_m"][2]/L+.25*c)<1e-10
print(json.dumps(dict(coverage=corner["mapped_W"]/mapped["total_W"],
                      clipping_nm=1e9*corner["clipping_shift_m"][2],
                      cell_nm=1e9*corner["cell_shift_m"][2])))


# Temperature return uses the same geometric overlaps, transposed.
from os_photonics.volume_feedback import steady_volume

cell = optical["device"]["cells"][0]
cell.update(dn_dK=0.,dk_dK=1e-3)
case = dict(optical=optical,grid=dict(grid,k_W_mK=k,faces={"z-":dict(temperature_K=ambient)}),
            reference_K=ambient,valid_K=[295,305],tolerance_K=1e-10,max_steps=8,
            power_tolerance_W=1e-15,rotate=True)
feedback = steady_volume(case)
assert feedback["status"] == "converged"
unit = feedback["mapping"]["total_W"]*c*L/(4*L**2*k)
mean = feedback["returned_temperature_K"][0]-ambient
rms = feedback["cell_std_K"][0]
# Three-cell series resistances give dimensionless rises (1/2,4/3,3/2).
assert abs(mean-unit*11/9)<1e-9
assert abs(rms-unit*(sum(f*(x-11/9)**2 for x,f in
                         zip([.5,4/3,1.5],[1/6,2/3,1/6])))**.5)<1e-9
assert abs(feedback["indices"][0][1]-.02-mean*.001)<2e-13
assert abs(feedback["history"][-1]["pairing_error_W_K"])<1e-20
print(json.dumps(dict(returned_rise_K=mean,spread_K=rms,center_rise_K=feedback["thermal_temperature_K"][1]-ambient,
                      pairing_error_W_K=feedback["history"][-1]["pairing_error_W_K"])))


# A synthetic change of slope inside one optical cell. Check the bias
# against the low-temperature corner, independent of the interpolator.
spec = dict(source="synthetic kink",kind="synthetic",
            planes=[dict(temperature_K=t,material=[1.8,.02+.001*max(0,t-300.6)])
                    for t in (295,300.6,305)])
optical["irradiance_W_m2"] = 1e10
optical["device"]["cells"] = [dict(ijk=[0,0,0],thermal_index=spec)]
variable = steady_volume(dict(case,max_steps=20))
assert variable["status"] == "converged"
cold,mid,hot = variable["thermal_temperature_K"]
avg = variable["returned_temperature_K"][0]
assert cold < 300.6 < min(avg,mid,hot)
summary = variable["index_averaging"][0]
assert abs(summary["difference"][1]-(300.6-cold)*.001/6)<1e-12
assert abs(variable["indices"][0][1]-(.02+.001*(avg-300.6)))<2e-13
print(json.dumps(dict(index_at_mean=summary["at_returned_K"],average_of_index=summary["averaged_index"],
                      cell_temperature_K=[cold,mid,hot],index_gap=summary["difference"][1])))
try:
    steady_volume(dict(case,valid_K=[294,305]))
except ValueError as exc:
    assert "span valid_K" in str(exc)
else:
    raise AssertionError("temperature table extrapolated")
