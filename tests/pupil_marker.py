"""Raw gain and marker ambiguity controls without a film solve."""
from os_photonics.pupil_marker import compare

def row(key,t,c,split,gain=2):
    return dict(id=key,T=t,C=c,dark=dict(id="off"+key,T=0,C=0,duration_ratio=20),
                gain_ratio=[gain,gain],split=split,
                table=[[500,[0,0],[1,1]],[501,[1,1],[0,0]],[502,[0,0],[1,1]]])
request = dict(source="synthetic",kind="synthetic",marker_nm=[500,502],
               independent_poisson=True,stable_dark=True,simultaneous=True,stationary_line=True,
               unsaturated=True,risk=.01,frames=[row("a",500000,750000,"fit"),row("b",250000,750000,"holdout",1)])
report = compare(**request)
assert report["status"]=="not_excluded"
low,high = report["fit_nm"]
assert low[0]<=500.25<=low[1] and high[0]<=501.75<=high[1] and low[1]<high[0]
assert report["holdout"][0]["share"][0]<=.25<=report["holdout"][0]["share"][1]
assert compare(**dict(request,stationary_line=False))["status"]=="unresolved"
dark = dict(request["frames"][0],T=0,C=0)
assert compare(**dict(request,frames=[dark,request["frames"][1]]))["fit_nm"]==[[500.,502.]]
bad = dict(request["frames"][1],gain_ratio=[2,2])
mismatch = compare(**dict(request,frames=[request["frames"][0],bad]))
assert mismatch["status"]=="holdout_mismatch" and mismatch["fit_nm"]==report["fit_nm"]
print(report["fit_nm"])
