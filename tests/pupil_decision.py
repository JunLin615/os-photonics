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
