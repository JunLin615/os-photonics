"""Independent scattering checks for continuous two-face acceptance."""
from itertools import product
from os_photonics import solve
from os_photonics.film_accept import check

bare = dict(substrate_n=1.5,substrate_thickness_nm=1e6,coherence=0)
band = dict(id="glass",angle_deg=0,polarization="s",range_nm=[500,700],
            quantity="R",limits=[.0769,.077])
result = check(bare,**band)
assert result["status"]=="pass" and result["outer"][0]<=1/13<=result["outer"][1]
for mu,p in product([0,1],"sp"):
    stack = dict(bare,substrate_thickness_nm=1200 if mu else 1e6,coherence=mu,
                 substrate_n=dict(source="synthetic",samples=[[580,1.5,0],[610,1.51,0]]),
                 layers=[dict(n=[2,.07],thickness_nm=76)],
                 back_layers=[dict(n=[1.3,.02],thickness_nm=100)],exit_n=1.1)
    case = dict(band,angle_deg=36,angle_range_deg=[35,37],polarization=p,
                range_nm=[599,601],scale_range=[.998,1.002],layer_errors_nm=[[-.1,.1],[-.2,.2]])
    def sample(w,a,f,x,y):
        def shift(side,e):
            layer = stack[side][0]
            return [dict(layer,thickness_nm=layer["thickness_nm"]*f+e)]
        return dict(stack,task="backside",wavelength_nm=w,angle_deg=a,polarization=p,
                    layers=shift("layers",x),back_layers=shift("back_layers",y))
    jobs = [sample(*args) for args in product([599,600,601],[35,36,37],[.998,1.002],[-.1,.1],[-.2,.2])]
    answers = solve(jobs)
    for q,limits in zip("RTA",([0,.55],[.3,1],[0,.6])):
        out = check(stack,**dict(case,quantity=q,limits=limits))
        print(mu,p,q,out["status"],out.get("intervals"),out.get("outer"))
        assert out["status"]=="pass"
        assert all(out["outer"][0]<=r["result"][q]<=out["outer"][1] for r in answers)
        bad = check(stack,**dict(case,quantity=q,limits=[0,0]))
        actual = solve(sample(600,36,1,0,0))["result"][q]
        assert bad["status"]=="fail" and abs(bad["value"]-actual)<1e-12
assert check(dict(bare,coherence=1),**dict(band,limits=[0,.2],max_intervals=1))["status"]=="unresolved"
for invalid in [dict(bare,coherence=.2),dict(bare,substrate_n=[1.5,.01]),dict(bare,alpha_power_m_inv=1)]:
    try:
        check(invalid,**band)
    except ValueError:
        continue
    raise AssertionError(invalid)
