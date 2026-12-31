"""Finite coated wedge. Direct spatial quadrature and analytic single film."""
import numpy as np
from os_photonics import wedge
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
p,dp = grid(.19,.24)
c = np.arcsin(p/1.5)+alpha
h = 1.5*np.sin(c)
x,dx = grid(*job["slit_R_nm"])
y,dy = grid(*job["slit_T_nm"])
def fields(x,p,a):
    m = project(x,p)
    return m@(a/np.sqrt(z(1,p))), m@(a*np.sqrt(z(1,p)))
front = dict(source="synthetic",edges_nm=[-43000,-3000,31000],
             thickness_nm=[[103],[42]],q_range=[.175,.245])
job.update(layers=[dict(n=1.8,thickness_nm=80)],samples=256)
lateral,dq = grid(*front["q_range"])

def coat(s,f,launch):
    U,V,W = z(1,s),z(1.8,s),z(1.5,s)
    if not launch:
        U,W = W,U
    r1,r2 = (U-V)/(U+V),(V-W)/(V+W)
    ref = out = 0
    for l,r,d in [(-43000,-3000,103),(-3000,31000,42)]:
        t,dt = grid(l,r)
        phase = np.exp(1j*k*d*V)
        offset = np.exp(1j*k*(80-d)*z(1,s))
        scale = f/(1+r1*r2*phase**2)
        rr = scale*(r1+r2*phase**2)*(offset**2 if launch else 1)
        tt = scale*(1+r1)*(1+r2)*phase*np.sqrt(W/U)*offset
        forw = project(t,s)
        inv = project(t,lateral).conj().T
        ref += k*dq*(inv@(dt*(forw@rr)))
        out += k*dq*(inv@(dt*(forw@tt)))
    return ref,out

prompt,a = coat(q,a,True)
R = [fields(x,lateral,prompt)]
T = []
b = np.arcsin(lateral/1.5)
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
        back = ret*np.exp(1j*k*90000*np.cos(c))*np.sqrt(np.cos(c)/np.cos(c-alpha))
        a,echo = coat(h,back,False)
        R.append(fields(x,lateral,echo))

result = wedge.solve(**job,rear_screen=screen,front_screen=front)
for row in result["cases"]:
    for port,paths,weights in [("R",R,dx),("T",T,dy)]:
        ref = sum((e*m.conj()).real@weights*row["coherence"]**abs(i-j)
                  for i,(e,_) in enumerate(paths) for j,(_,m) in enumerate(paths))
        print(port,ref,row["slit_"+port+"_W"])
        assert abs(ref-row["slit_"+port+"_W"])<3e-9
assert result["media_by_beam"][0]["front_screen"] == front
with np.testing.assert_raises(ValueError):
    wedge.solve(**job,front_screen=dict(front,q_range=[0,1.01]))
assert wedge.solve(**job,front_screen=front)["cases"][0]["slit_R_W"]>0
