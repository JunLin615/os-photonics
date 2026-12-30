"""Common shift and gain, including hidden identical pilot images."""
from fractions import Fraction as F
from os_photonics.pupil_registration import solve, _keep


def frame(name,probe,y):
    return dict(id=name,probe_u=probe,count=int(1e8*y),reference_count=10**8,
                signal_dark=dict(count=0,duration_ratio=10),reference_dark=dict(count=0,duration_ratio=10),
                stable_background=True)


common = dict(source="synthetic",kind="synthetic",period_u=.001,blocked_u=.00005,
              unit_ratio=[.9,1.1],weight_error=0,chromatic_error=0,linear_poisson=True,
              simultaneous=True,shared_ratio=True,unsaturated=True,alpha=.02)
clear = frame("clear",None,1)
# Low at -25 and high at +25 (units 1e-6) agree at every coordinate.
rows = [clear,frame("first",[0,.0001],.75),frame("last",[.0009,.001],.75),
        frame("central",[.0001,.0009],1)]
request = dict(common,frames=rows,shift_u=[-.000025,.000025])
result = solve(**request)
assert result["compatible"]==["low","high"] and result["geometric_alias"]
for name,s in (("low",-.000025),("high",.000025)):
    assert any(a<=s<=b for a,b in (row["shift_u"] for row in result["cells"][name]))
assert solve(**dict(request,shift_u=[-.00001,.00001]))["status"]=="incompatible"
assert solve(**dict(request,shared_ratio=False))["status"]=="unresolved"
for delta in range(-10,11):
    # A probe spanning the entire period can never distinguish the hypotheses.
    assert _keep(F(10),F(3),(F(0),F(10)),F(delta))==F(7,10)
# Both probes fit alone at different shifts but never together.
contradiction = [clear,frame("first",[0,.0001],.5),frame("last",[.0009,.001],.5)]
for row in contradiction[1:]:
    assert solve(**dict(request,frames=[clear,row],shift_u=[-.00005,.00005]))["compatible"]
assert solve(**dict(request,frames=contradiction,shift_u=[-.00005,.00005]))["status"]=="incompatible"
assert solve(**dict(request,shift_u=[0,.00005]))["compatible"]==["high"]
for change in (dict(frames=[clear]),dict(unit_ratio=[0,1]),dict(blocked_u=.001)):
    try:
        solve(**dict(request,**change))
    except ValueError:
        continue
    raise AssertionError(change)
print("Periodic pilot registration checks passed")
