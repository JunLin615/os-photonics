"""Adverse sign constraints can select an edge interior at unequal brightness."""
from os_photonics.pupil_decision import rank

result = dict(status="unresolved",spectrum=dict(status="not_excluded",fit_vertices=[
    ["1","0","0"],["0","1","0"],["0","0","1"]]),vertex_residual_W=[[-2,-2],[1,1],[2,2]])
# Pure shares 0,1,.5 and totals 1,3,1. A nonpositive mixture can
# reach 6/7 by combining one third of the first and two thirds of the second.
pair = dict(id="one",T=[[0,0],[3,3],[.5,.5]],C=[[1,1],[0,0],[.5,.5]],nominal=.95)
def test(adverse,case=result):
    return rank(result=case,adverse=adverse,candidates=[pair])
low = test("nonpositive")
assert low["status"]=="separated"
a,b = low["best"]["adverse_share"]
assert a==0 and 6/7<=b<=6/7+1e-15
high = test("nonnegative")
assert high["status"]=="unresolved" and high["best"]["adverse_share"]==[.25,1]
assert test("nonpositive",dict(result,vertex_residual_W=[[1,2]]*3))["status"]=="already_excluded"
assert test("nonpositive",dict(result,vertex_residual_W=[[0,0]]*3))["best"]["adverse_share"]==[0,1]
assert test("nonpositive",dict(result,status="holdout_mismatch"))["status"]=="unresolved"
print("Projected",a,b,high["best"]["adverse_share"])

from os_photonics.pupil_followup import decide,plan

candidate = {k:v for k,v in pair.items() if k!="nominal"}
def follow(bounds):
    return plan(result=dict(result,alpha=.05,vertex_residual_W=bounds),candidates=[candidate],risk=.01)

assert follow([[0,0]]*3)["selected"] is None
study = follow(result["vertex_residual_W"])
assert study["combined_risk"]==.06 and study["selected"]["id"]=="one"
exposure = dict(id="on",T=900000,C=100000,dark=dict(id="blocked",T=0,C=0,duration_ratio=10))
request = dict(design=study,setting="one",exposure=exposure,same_distribution=True,
               independent_poisson=True,simultaneous=True,unsaturated=True,
               stable_dark=True,calibration_valid=True,fresh=True)
assert decide(**request)["status"]=="above"
assert decide(**dict(request,exposure=dict(exposure,T=1)))["status"]=="below"
assert decide(**dict(request,exposure=dict(exposure,T=100000)))["status"]=="unresolved"
assert decide(**dict(request,fresh=False))["status"]=="unresolved"
try:
    decide(**dict(request,setting="two"))
except ValueError:
    pass
else:
    raise AssertionError("unplanned command accepted")

bounded = dict(candidate,T=[[.1,.1],[2.9,2.9],[.5,.5]],C=[[.9,.9],[.1,.1],[.5,.5]])
bounded_plan = plan(result=dict(result,alpha=.05),candidates=[bounded],risk=.01)
zero = dict(exposure,T=0,C=0)
assert decide(**dict(request,design=bounded_plan,exposure=zero))["status"]=="unresolved"
assert decide(**dict(request,design=bounded_plan,exposure=dict(exposure,T=100000000)))["status"]=="incompatible"
assert decide(**dict(request,design=bounded_plan,calibration_valid=False))["status"]=="unresolved"

# All upper endpoints positive, but some lower endpoints negative.
nested = dict(result,alpha=.05,vertex_residual_W=[[-2,1],[1,1],[2,2]])
for goal,expected in (("above","planned"),("below","unresolved"),("both","unresolved")):
    assert plan(result=nested,candidates=[candidate],risk=.01,goal=goal)["status"]==expected
