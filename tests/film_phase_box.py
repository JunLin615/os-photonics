"""Joint phase ranges versus independent scattering samples."""
from itertools import product
from math import remainder, pi
from os_photonics import solve
from os_photonics.film_accept import check

band = dict(id="retarder",angle_deg=36,angle_range_deg=[35,37],range_nm=[598,602],
            polarization="ps",quantity="t_error_rad",limits=[0,.18],target_rad=0,
            scale_range=[.999,1.001],layer_errors_nm=[[-.1,.1]])
layer = dict(n=[2,.06],thickness_nm=78)
glass = dict(substrate_n=1.5,layers=[layer])
for channel,pol,target,delay in [('t','ps',0,0),('r','s',0,0),('t','p',0,.42),('t','p',0,.50)]:
    case = dict(band,quantity=channel+'_error_rad',polarization=pol,target_rad=target,delay_fs=delay)
    def error(w,a,f,e):
        values = solve([dict(task="film",substrate_n=1.5,angle_deg=a,wavelength_nm=w,polarization=p,
                             layers=[dict(layer,thickness_nm=78*f+e)]) for p in pol])
        phases = [v['result'][channel+'_phase_rad'] for v in values]
        return abs(remainder(phases[0]-sum(phases[1:])-target-2*pi*299.792458*delay/w,2*pi))
    result = check(glass,**case)
    print(pol,channel,result)
    if channel=='r' or delay==.42:
        assert result['status']=='fail' and abs(result['value']-error(600,36,1,0))<1e-12
    else:
        assert result['status']=='pass'
        for args in product([598,602],[35,37],[.999,1.001],[-.1,.1]):
            assert result['outer'][0]<=error(*args)<=result['outer'][1]

bare = dict(substrate_n=1.5)
args = dict(band,polarization="s",quantity="r_error_rad",target_rad=-pi,layer_errors_nm=None)
assert check(bare,**args)["status"]=="pass"
assert check(dict(substrate_n=1),**dict(args,max_intervals=2,limits=[0,pi]))["status"]=="unresolved"
plate = dict(substrate_n=1,substrate_thickness_nm=150,coherence=1)
path = dict(args,quantity="t_error_rad",angle_deg=0,angle_range_deg=None,target_rad=0,
            delay_fs=150/299.792458,limits=[0,.001])
assert check(plate,**path)["status"]=="pass"
try:
    check(dict(plate,coherence=.3),**path)
except ValueError:
    pass
else:
    raise AssertionError
