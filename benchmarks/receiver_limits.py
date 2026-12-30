"""Three synthetic receiver controls through the installed entry point."""
import json
import math
import subprocess
import sys
from os_photonics import solve

o,z = [1,0],[0,0]
fields = dict(Ex_V_m=[[o],[o]],Hy_A_m=[[o],[o]],Ey_V_m=[[z,z]],Hx_A_m=[[z,z]])
def basis(e):
    return dict(source="synthetic unit-flux traces",wavelength_nm=1000,spacing_nm=1e9,
        channels=["a","b"],port_ids=["L","R"],reference_planes_nm=[0,0],
        modes=[dict(fields=fields,n_eff=1,n_eff_error=0,relative_error=e) for _ in range(2)])
q = math.sqrt(.5)
target = dict(basis(.2),S=[[[q,0],[0,q]],[[0,q],[q,0]]])
coherent = dict(source="synthetic quadrature waves",incident=[o,[0,1]])
track = dict(task="porttrack",reference=basis(0),target=target,
             error_source="synthetic field bound",coherent=coherent)
cube = {"task":"cubereceiver","device":{"task":"cubewave","wavelength_nm":532,"pitch_nm":40,"cells":[{"ijk":[0,0,0],"n":1.5}]},"axis":[0,0,1],"x_axis":[1,0,0],"distance_m":0.001,"size_m":[0.0006,0.0004],"irradiance_W_m2":1000,"reference_W":1e-12}
cube.update(distance_m=.1,size_m=[.00002,.00002],nodes=4)
mode = solve(cube)["result"]
x,y = mode["mode_sqrt_W"]
cube.update(reference_W=mode["mode_W"],reference_phase_rad=math.atan2(y,x),
            reference_phase_halfwidth_rad=1e-8)

device = dict(wavelength_nm=600, period_nm=720, period_y_nm=420,
              substrate_n=1.15, angle_deg=4, azimuth_deg=12,
              layers=[dict(indices=[[2, 1], [1, 1]], thickness_nm=70),
                      dict(indices=[[1, 2], [1, 1]], thickness_nm=70)])
front = dict(side="front", m=0, n=0, polarization="p")
rear = dict(side="rear", m=-1, n=0, polarization="s")
pair = dict(inputs=[dict(p, power_W=0.0005) for p in (front, rear)],
            coherence=[0, 0], radius=1)
select = dict(metric="pair_power", outputs=[rear], pair=pair,
              compare_harmonics=2, tolerance=0.005)

grating = dict(task="crossedgap",source="synthetic",device=device,select=select,
               gap_nm=1500,gap_n=1.2,atol=.001)
batch = [track,dict(track,coherent=dict(coherent,receive_channels=["a"])),cube,grating]
records = solve(batch)
cli = subprocess.check_output([sys.executable,"-I","-m","os_photonics"],
                              input=json.dumps(batch),text=True)
assert records==json.loads(cli)
total,dark,tiny,gap = [row["result"] for row in records]
all_ports = total["coherent"]["interval_W"]
one = dark["coherent"]["interval_W"]
weak = tiny["phase_interval"]["minus_W"]
harmonics = gap["selection"]["refinement"]["harmonic"]["worst_W"]
assert all(abs(p-2)<1e-12 for p in all_ports)
assert abs(one[0])<1e-12 and abs(one[1]-.08)<1e-12
assert 1e-40<weak[0]<2e-40 and 9e-40<weak[1]<1e-39
assert 8.4e-6<harmonics<8.5e-6
print("Receiver checks W",all_ports,one,weak,harmonics)
