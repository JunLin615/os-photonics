"""Independent SciPy LP extrema against the strip relaxation."""
from scipy.optimize import linprog
from os_photonics import film_surface as s

state = s.register(dict(m=dict(range_nm=[500,600],duration_s=1,controls=[[[.8,1.2]]*2]*3)))
matrix,limits = [],[]
def observation(t,x):
    return dict(instrument="m",time_s=t,range_nm=[500+100*x]*2)
def weights(t,x):
    return [u*v for u in ((1-t)**2,2*t*(1-t),t*t) for v in (1-x,x)]

for t,x,a,b in [(0,.5,.93,.98),(.25,.2,.95,1.01),(.9,.9,1.01,1.04)]:
    w = weights(t,x)
    matrix.extend([w,[-z for z in w]])
    limits.extend([b,-a])
    state = s.constrain(state,observation(t,x),[a,b])
for i in range(6):
    for j in range(6):
        t,x = i/5,j/5
        l,h = s.project(state,observation(t,x))
        for k in (1,-1):
            r = linprog([k*u for u in weights(t,x)],matrix,limits,bounds=(.8,1.2))
            assert r.success and l-1e-12<=k*r.fun<=h+1e-12
print("72 independent LP extrema enclosed")

# Two independent time-dependent gains and a single reference offset.
spec = dict(range_nm=[500,600],duration_s=1,controls=[[[.96,1.04]]]*2,
            reference=dict(id="plate",offset=[-.08,.08]))
state = s.register(dict(A=spec,B=spec))
matrix,limits = [],[]
def joint(m,t):
    u = [1-t,t]
    return [1]+(u+[0,0] if m=="A" else [0,0]+u)
for m,t,a,b in [("A",0,.94,.97),("B",1,1.01,1.03),("A",.5,.97,.99)]:
    w = joint(m,t)
    matrix.extend([w,[-z for z in w]])
    limits.extend([b,-a])
    state = s.constrain(state,dict(observation(t,.5),instrument=m),[a,b])
for m in ("A","B"):
    for i in range(6):
        t = i/5
        l,h = s.project(state,dict(observation(t,.5),instrument=m))
        for k in (1,-1):
            r = linprog([k*u for u in joint(m,t)],matrix,limits,bounds=[(-.08,.08)]+[(.96,1.04)]*4)
            assert r.success and l-1e-12<=k*r.fun<=h+1e-12
print("24 shared-reference LP extrema enclosed")
