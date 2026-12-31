"""Compare continuous E,H bounds to independent local scattering derivatives."""
from itertools import product
from os_photonics import solve
from os_photonics.film_accept import check

n = dict(source="synthetic",samples=[[500,2.1,.04],[700,1.9,.08]])
stack = dict(substrate_n=1.5,layers=[dict(n=n,thickness_nm=78)])
band = dict(id="pulse",angle_deg=36,angle_range_deg=[35,37],range_nm=[598,602],
            scale_range=[.999,1.001],layer_errors_nm=[[-.1,.1]])
samples = [(600,36,1,0),*product([598,602],[35,37],[.999,1.001],[-.1,.1])]
refs = [o["result"] for o in solve([
    dict(task="delay",method="local",angle_deg=a,wavelength_nm=w,polarization=p,
         substrate_n=1.5,layers=[dict(n=n,thickness_nm=78*s+e)])
    for w,a,s,e in samples for p in "ps"])]
for q,pol,limits in [("r_gd_fs","p",[.15,.45]),("t_gdd_fs2","p",[-.16,.08]),
                     ("r_gdd_fs2","s",[-1,1]),("t_gd_fs","ps",[-.1,.1])]:
    channel,metric = q.split("_",1)
    args = dict(band,quantity=q,polarization=pol)
    bound = check(stack,limits=limits,**args)
    bad = check(stack,limits=[5,6],**args)
    print(q,pol,bound["intervals"],bound["outer"],bad["value"])
    assert bound["status"]=="pass" and bad["status"]=="fail"
    for i,(p,s) in enumerate(zip(refs[::2],refs[1::2])):
        values = dict(p=p[channel][metric],s=s[channel][metric])
        value = values[pol[0]]-(values["s"] if pol=="ps" else 0)
        assert bound["outer"][0]<=value<=bound["outer"][1]
        if not i:
            assert abs(bad["value"]-value)<1e-11

plate = dict(substrate_n=1,substrate_thickness_nm=150,coherence=1)
args = dict(id="matched",polarization="s",angle_deg=0,range_nm=[599,601])
for q,value in [("t_gd_fs",150/299.792458),("t_gdd_fs2",0.)]:
    result = check(plate,quantity=q,limits=[value-.01,value+.01],**args)
    assert result["status"]=="pass" and result["outer"][0]<=value<=result["outer"][1]
null = check(plate,quantity="r_gd_fs",limits=[-10,10],max_intervals=2,**args)
assert null["status"]=="unresolved" and null["outer"] is None
for unsupported in [dict(plate,coherence=.9),
                    dict(substrate_n=dict(n,samples=[[550,1.5,0],[600,1.52,0],[650,1.5,0]]))]:
    try:
        check(unsupported,quantity="t_gd_fs",limits=[0,1],**args)
    except ValueError:
        continue
    raise AssertionError
