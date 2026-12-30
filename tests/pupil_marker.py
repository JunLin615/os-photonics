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

# Two disjoint normalized power slabs give optical shares 0 and 1.
# Their different photon energies make equal detected counts correspond
# to unequal powers. A different held mixture must be rejected.
mixture = dict(first=dict(offsets_nm=[-2,-1],heights=[2,2]),
               second=dict(offsets_nm=[1,2],heights=[1,1]),
               fraction=[0,1],tolerance_nm=1e-6)
table = [[x,[p,p],[1-p,1-p]] for x,p in ((8,0),(9,0),(11,1),(12,1))]
pairs = [dict(row(k,500000,500000,split,1),table=table) for k,split in zip("ab",("fit","holdout"))]
model = dict(request,marker_nm=[10,10],frames=pairs,mixture=mixture)
fit = compare(**model)
assert fit["status"]=="not_excluded"
a,b = fit["fit_fraction"]
assert a<=8.5/20<=b<.5
pairs[1].update(T=900000,C=100000)
rejected = compare(**model)
assert rejected["status"]=="holdout_mismatch" and rejected["holdout"]==fit["holdout"]
assert compare(**dict(model,mixture=dict(mixture,fraction=[.5,1])))["status"]=="fit_mismatch"

# Identical shares leave two distant wavelengths unresolved. A sloped
# detector separates them, unless gain calibration erases that gap.
from os_photonics.pupil_choice import rank

design = dict(mixture=dict(mixture,fraction=[1,1]),marker_nm=[10,20],
              fit_boxes=[["10","10","1","1"],["20","20","1","1"]])
flat = dict(id="flat",gain_ratio=[1,1],table=[[w,[.5,.5],[.5,.5]] for w in [8,22]])
slope = dict(id="slope",gain_ratio=[1,1],table=[[8,[0,0],[1,1]],[22,[1,1],[0,0]]])
decision = rank(fit=design,candidates=[flat,slope],width=.01)
assert decision["selected"]=="slope" and decision["scores"][1]["diameter_nm"]==0
assert decision["scores"][0]["diameter_nm"]==10
slope.update(gain_ratio=[.001,1000])
assert rank(fit=design,candidates=[flat,slope],width=.01)["selected"]=="flat"
slope.update(gain_ratio=[1,1])
two = rank(fit=design,candidates=[flat,dict(flat,id="two"),slope],width=.01,paired=True)
assert two["pair"]==["flat","slope"]
assert [r["diameter_nm"] for r in two["pairs"]]==[10,0,0]
