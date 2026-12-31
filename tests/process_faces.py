"""Two coated faces and variable spacer against independent field transfer."""
import cmath
from math import sin, radians, pi
from os_photonics import process_film, process_table
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
study["job"]["layer_radius_nm"] = [0]
stack = dict(substrate_n=1.52,substrate_thickness_nm=120000,exit_n=1.13,coherence=1,
             layers=[dict(material_id="H",thickness_nm=75,bounds_nm=[74,76])],
             back_layers=[dict(n=[1.85,.06],thickness_nm=88,bounds_nm=[87,89])])
device = dict(id="part",unit="A",stack=stack,axes=[None,None],method="taylor",
              layer_errors_nm=[[0,0],[.01,.02]],substrate_error=dict(axis="run",delta_nm=-.6),
              index_errors=[None,dict(axis="run",delta_n=.001,delta_k=-.002)])
sample = dict(wavelength_nm=600,angle_deg=36)
system = dict(id="fresh",source="synthetic",resolution_nm=.1,layer_radius_nm=[],
    export_table=True,export_process_boxes=True,stacks=[device],
    error_axes=[dict(id="run",source="synthetic",resolution=1)],
    rows=[dict(id="T",device="part",quantity="T",limits_W=[0,.001],
               samples=[dict(sample,polarization="s",power_W=.001)])])
study["systems"] = [system]
launch = dict(power_W=.001,jones=[[.6,0],[0,0]],counter_jones=[[0,.8],[0,0]])
films = [dict(device="part",samples=[dict(sample,launch=launch)],heat_basis=True)]
bundle = process_film.bind(study=study,system_id="fresh",films=films,enclose=True)
loads = process_table.reheat(bundle=bundle,illuminations=[dict(device="part",sample_index=0,launch=launch)])
assert len(loads["cells"])==2
h = sin(radians(36))
for cell,box,result in zip(bundle["data"]["cells"],bundle["data"]["base"]["models"][0]["process_boxes"],loads["cells"]):
    film, = cell["films"]
    assert film["substrate_index"]==1
    load = result["loads"]["part"]
    print(cell["point"],film["process_radii"],load)
    assert load["layer_W"][:2]==[0,0]
    for z in [*box[1],cell["point"][1]]:
        for e in [*box[-1],cell["point"][-1]]:
            layers = [(2,75),(1.52,120000-.6*z),(1.85+.06j+(.001-.002j)*z,88+e)]
            for p in (0,1):
                def admittance(n):
                    q = cmath.sqrt(n*n-h*h)
                    return n*n/q if p else q
                for side in (0,1):
                    a,b = [admittance(n) for n in ((1.13,1) if side else (1,1.13))]
                    E,H = 1,b
                    for n,t in layers if side else reversed(layers):
                        y = admittance(n)
                        delta = 2*pi*t*cmath.sqrt(n*n-h*h)/600
                        c,v = cmath.cos(delta),-1j*cmath.sin(delta)
                        E,H = c*E+v*H/y,c*H+v*y*E
                    r,t = (-1)**p*(E-H/a)/(E+H/a),2*cmath.sqrt(b/a)/(E+H/a)
                    for j,value in enumerate((r,t)):
                        k = 2*side+j
                        nominal = complex(*film["converters"][k]["samples"][0]["matrix"][p][p])
                        assert abs(value-nominal)<=film["process_radii"][0][k]<.1
                        if (z,e)==(cell["point"][1],cell["point"][-1]):
                            assert abs(value-nominal)<1e-12
                    if not side:
                        left,right = .6*r,.6*t
                    elif not p:
                        heat = .001*(1-abs(left+.8j*t)**2-abs(right+.8j*r)**2)
                        lo,hi = load["layer_ranges_W"][2]
                        assert lo<=heat<=hi
                        if (z,e)==(cell["point"][1],cell["point"][-1]):
                            assert abs(heat-load["layer_W"][2])<1e-15
stack.update(coherence=.4)
try:
    process_film.bind(study=study,system_id="fresh",films=films,enclose=True)
except ValueError as exc:
    assert "coherent plate" in str(exc)
else:
    raise AssertionError("partial round-trip coherence used as a Jones amplitude")
