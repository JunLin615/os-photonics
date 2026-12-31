"""Closed form thermal response against independent finite-volume balances."""
import numpy as np
from os_photonics._process_column import rise

def pairs(x):
    return [[a,a] for a in x]

args = dict(thickness_nm=pairs([70,140,120]),power_W=pairs([.001,.002,.0005]),
            area_m2=1e-10,conductivity_W_mK=[1.4,2.0,1.2],contacts_K_W=[300,120])
for f,b in [(100,400),(0,0),(None,300),(200,None)]:
    args.update(front_K_W=f,rear_K_W=b)
    exact = rise(**args,profile="uniform")
    outer = rise(**args)
    r = np.array([500.,700.,1000.])
    p = np.array([.001,.002,.0005])
    count = 40
    dx = np.repeat(r/count,count)
    g = (dx[1:]+dx[:-1])/2
    g[count-1::count] += [300,120]
    D = np.diff(np.eye(len(dx)),axis=0)
    M = D.T@(D/g[:,None])
    if f is not None:
        M[0,0] += 1/(f+dx[0]/2)
    if b is not None:
        M[-1,-1] += 1/(b+dx[-1]/2)
    def solve(q):
        return np.linalg.solve(M,q).reshape(3,count).mean(axis=1)
    uniform = solve(np.repeat(p/count,count))
    assert np.max(np.abs(uniform-np.array(exact)[:,0]))<.0002
    for j in [0,10,19,34,39]:
        q = np.zeros_like(dx)
        q[j::count] = p
        for (lo,hi),x in zip(outer,solve(q)):
            assert lo<=x<=hi
    print(f,b,exact,outer)
