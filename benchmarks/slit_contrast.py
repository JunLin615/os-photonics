"""Prospective additional observations of the calibrated opposite-sign witnesses."""
import sys
import json
from slit_counter_witness import nodes,trial,reference,np,_json
from os_photonics.slit_contrast import design,assess

OPTICS = (-.11,-.028,.093,-.047,-.023)
BEAM = (1-.00012)*np.exp(-1j*np.deg2rad(.009))


def predictions(floor,order,n):
    c = trial(OPTICS,-.00012,-.009,False,floor,True)
    x,w = nodes(OPTICS,n)
    w /= w.sum()
    angles = np.arange(15,166,15)
    t = np.deg2rad(angles[:,None]+.5*x)
    m = np.arange(order+1)
    u = np.pi*(m+.5)/(order+1)
    out = {}
    for command in (1j,-1j,1,-1):
        y = reference(532,c["radius_nm"],0,mean=complex(*c["n"]),counter=command*BEAM,
                      order=order,angles_deg=np.rad2deg(np.r_[u,t.ravel()]))["amplitude"]
        # The fixed-order angular response is a polynomial in cos(theta).
        # Sample directly for the center. Differentiate its cosine expansion.
        coefficients = 2*np.cos(m[:,None]*u)@y[:len(u)]/len(u)
        coefficients[0] /= 2
        field = np.einsum("ijk,j->ik",y[len(u):].reshape(len(angles),len(x),2),w)
        shifted = np.einsum("ijk,j->ik",np.sin(t[:,:,None]*m),w)
        slope = -(shifted*m)@coefficients
        curvature = (m*m)@abs(coefficients)*sum(abs(w))
        motion = np.deg2rad(.10002)
        rem = abs(slope)*np.deg2rad(.00002)+curvature*motion**2/2
        rem += 1e-6*(abs(field)+motion*abs(slope)+curvature*motion**2/2)
        for i,angle in enumerate(angles):
            for k in range(2):
                out[command,int(angle),k] = dict(field=_json(field[i,k]),
                    shift=_json(slope[i,k]*np.deg2rad(.1)),remainder=float(rem[i,k]))
    return out


def study(a,b,mode,linked):
    rows = []
    for key in a:
        z,t,k = key
        if (mode!="all" and not z.imag) or (mode=="original" and t!=90):
            continue
        rows.append(dict(group="shared" if linked else str((z,t)),first=a[key],second=b[key]))
    return dict(rows=rows,gain=.001,error=.0001021)


def challenge(export):
    a,b = [predictions(f,12,24) for f in (1e-25,-1e-22)]
    weights = {}
    for mode in ("original","angles","all"):
        for linked in (False,True):
            q = study(a,b,mode,linked)
            fit = design(**q)
            weights[mode,linked] = fit["weights"]
            if export and mode=="all" and linked:
                print(json.dumps(dict(q,weights=fit["weights"])))
                return
    b2 = predictions(-1e-22,14,40)
    for floor in (1e-25,2e-25,5e-25):
        p = predictions(floor,14,40)
        p0 = a if floor==1e-25 else predictions(floor,12,24)
        delta = max(abs(complex(*s[k]["field"])-complex(*v[k]["field"]))
                    for s,v in ((b,b2),(p0,p)) for k in s)
        for (mode,linked),w in weights.items():
            report = assess(**study(p,b2,mode,linked),weights=w)
            print(floor,mode,linked,delta,report["gap"],"pass",delta<1e-8 and report["gap"]>0)


if __name__=="__main__":
    challenge("--export" in sys.argv)
