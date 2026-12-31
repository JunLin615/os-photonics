"""Compare both polarizations and two wavelengths with open3d."""
import runpy
from pathlib import Path

pulse = runpy.run_path(str(Path(__file__).with_name("yee3d_open.py")))["pulse"]
for layers in (3,9):
    result = pulse(layers,200,wavelengths_nm=[420,600])
    print(layers,result["spectrum"])
    lines = result["spectrum"]
    if layers==3:
        coarse = lines
    else:
        for a,b in zip(coarse,lines):
            assert a["infinite_V_s_m"]==b["infinite_V_s_m"]
            assert b["relative_l2"]<min(.02,a["relative_l2"])
            assert b["quadrature_change_V_s_m"]<1e-26
