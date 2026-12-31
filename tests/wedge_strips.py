"""Finite coated wedge. Direct spatial quadrature and analytic single film."""
import numpy as np
from os_photonics import wedge, wedge_system
from os_photonics.utilities import guide

job = guide("wedge")["example"]
job.update(beams=job["beams"][:1], samples=128, returns=2,
           back_layers=[dict(n=2,thickness_nm=100)])
screen = dict(source="synthetic", edges_nm=[-17000,9000,42000],
              thickness_nm=[[65],[135]], q_range=[.19,.24])
k = 2*np.pi/532
alpha = np.radians(.08)
g,w = np.polynomial.legendre.leggauss(112)
def grid(l,r):
    return (l+r+(r-l)*g)/2, w*(r-l)/2

def project(x,p):
    return np.exp(1j*k*np.outer(x,p))/np.sqrt(2*np.pi)

def z(n,p):
    return np.sqrt(n*n-p*p)

q = np.sin(np.radians(12))+8*g/(k*30000)
a = np.exp(-16*g*g)
dk = 8*w/30000
a = a*np.sqrt(.0005/(a*a@dk))*dk
b = np.arcsin(q/1.5)
p,dp = grid(.19,.24)
c = np.arcsin(p/1.5)+alpha
h = 1.5*np.sin(c)
x,dx = grid(*job["slit_R_nm"])
y,dy = grid(*job["slit_T_nm"])
def fields(x,p,a):
    m = project(x,p)
    return m@(a/np.sqrt(z(1,p))), m@(a*np.sqrt(z(1,p)))
R = [fields(x,q,a*(z(1,q)-z(1.5,q))/(z(1,q)+z(1.5,q)))]
T = []
a *= 2*np.sqrt(z(1,q)*z(1.5,q))/(z(1,q)+z(1.5,q))
for j in range(3):
    u = b+alpha
    s = 1.5*np.sin(u)
    U,V,W = z(1.5,s),z(2,s),z(1,s)
    f = a*np.exp(1j*k*60000*1.5*np.cos(b))*np.sqrt(np.cos(u)/np.cos(b))
    r1,r2 = (U-V)/(U+V),(V-W)/(V+W)
    ret = out = 0
    for l,r,d in [(-17000,9000,65),(9000,42000,135)]:
        t,dt = grid(l,r)
        phase = np.exp(1j*k*d*V)
        scale = f/(1+r1*r2*phase**2)
        rr = scale*(r1+r2*phase**2)
        tt = scale*(1+r1)*(1+r2)*phase*np.sqrt(W/U)*np.exp(1j*k*W*(100-d))
        forw = project(t,s)
        inv = project(t,p).conj().T
        ret += k*dp*(inv@(dt*(forw@rr)))
        out += k*dp*(inv@(dt*(forw@tt)))
    T.append(fields(y,p,out))
    if j<2:
        b = c
        back = ret*np.exp(1j*k*90000*np.cos(c))*np.sqrt(np.cos(c)/np.cos(c-alpha))
        G,H = z(1.5,h),z(1,h)
        R.append(fields(x,h,back*2*np.sqrt(G*H)/(G+H)))
        a = back*(G-H)/(G+H)

result = wedge.solve(**job,rear_screen=screen)
for row in result["cases"]:
    for port,paths,weights in [("R",R,dx),("T",T,dy)]:
        ref = sum((e*m.conj()).real@weights*row["coherence"]**abs(i-j)
                  for i,(e,_) in enumerate(paths) for j,(_,m) in enumerate(paths))
        print(port,ref,row["slit_"+port+"_W"])
        assert abs(ref-row["slit_"+port+"_W"])<3e-9
plate = dict(job,rear_screen=screen)
del plate["coherence"]
band = wedge_system.solve(plate=plate,coherence_range=[0,1],
                         channels=[dict(id="R",port="R",weights=[1],max_W=.0005)])
assert band["media_by_beam"][0]["rear_screen"]==screen
for bad in [dict(q_range=[.2,1]),dict(thickness_nm=[[99]]),dict(edges_nm=[1,3,2])]:
    with np.testing.assert_raises(ValueError):
        wedge.solve(**job,rear_screen=dict(screen,**bad))
