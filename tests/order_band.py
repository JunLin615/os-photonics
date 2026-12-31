"""Two independent TE interface calculations and a joint overload check."""
import json
from itertools import product
import numpy as np
from os_photonics import order_bank, order_near as near

geometry = dict(period_nm=220,layers=[dict(thickness_nm=40,indices=[["glass"]])])
nodes = [dict(wavelength_nm=w,angle_deg=a,azimuth_deg=0,substrate_n=1.5,materials={"glass":1.5})
         for w,a in [*product([600,610],[0,10]),(605,5)]]
model = dict(source="synthetic interface",solver="crossed",nodes=nodes,
             harmonics=[1,2],tolerance=1e-7,exterior_fields=True)
grid = dict(tolerance_xy=.1,knots_nm=[600,610],angles_deg=[0,10],
            max_step_nm=10,max_step_deg=10,tolerance=.1)
quadrature = [dict(K=[0,0],weight_K2=.5)]
center = [0,0,70]


def line(wave,gain,amplitude):
    def face():
        return dict(cells=[dict(n=[1.7,.15],center_nm=center)],pitch_nm=40,points_nm=[[0,0,0]])
    sensor = dict(source="synthetic split",kind="synthetic",wavelength_nm=wave,
                  R=[dict(center_nm=center,A_per_absorbed_W=gain,collection=[.8,.1])],
                  T=[dict(center_nm=center,A_per_absorbed_W=.4,collection=[0,1])])
    return dict(front=face(),rear=face(),beams=[dict(ps_V_m=[[0,0],[0,amplitude]],angle_deg=0)],
                wavelength_nm=wave,calibration=sensor)


def reference(wave,gain,amplitude,depth=40):
    # Scalar Fresnel reflection and reciprocal transmission at K=0.
    k = 2*np.pi/wave
    eps = (1.7+.15j)**2
    n = np.array([1.,1.5])
    inv = (eps+2*n*n)/(3*n*n*(k*40)**3*(eps-n*n))
    u,v = np.exp(1j*k*np.array([70,1.5*(70+depth)]))
    matrix = np.diag(inv-1j*n/(6*np.pi))
    matrix -= 1j*.5/(8*np.pi**2*2.5)*np.array([[-.5*u*u,2*u*v],[2*u*v,.5/1.5*v*v]])
    moment = np.linalg.solve(matrix,1j*amplitude*np.array([1/u-.2*u,.8*v]))
    r,t = -inv.imag*abs(moment)**2/(2*376.730313*(k*1e9)**2)
    return np.array([.8*gain*r,.1*gain*r+.4*t])


def inputs():
    return dict(lines=[line(600,.5,2),line(610,.9,1.5)],
                positive=dict(dark_A=1e-20,limit_A=1e-18),negative=dict(dark_A=2e-20,limit_A=1e-18),
                tolerance_V_m=1e-8,tolerance_A_m=1e-10,tolerance_W=1e-25,tolerance_A=1e-25)


if __name__=="__main__":
    table = near.reduce_grid(order_bank.solve(**model,geometry=geometry),**grid)
    job = inputs()
    for row in job["lines"]:
        for name,side in zip(("front","rear"),"RT"):
            row[name]["return_bank"] = near.weyl_bank(table,side=side,nodes=quadrature,
                                                       wavelength_nm=row["wavelength_nm"],both=True)
    out = near.band(table,**json.loads(json.dumps(job)))
    assert out["status"]=="within_tolerance"
    p,m = reference(600,.5,2)+reference(610,.9,1.5)+[1e-20,2e-20]
    print(out["readings"],p,m)
    np.testing.assert_allclose(list(out["readings"].values()),[p,m,p-m,p+m],atol=0,rtol=1e-10)
    raw = out
    job["positive"]["limit_A"] = float(.8*p)
    out = near.band(table,**job)
    assert out["status"]=="overload" and all(not any(r["overload"]) for r in out["lines"])
    job["lines"][1]["beams"][0]["angle_deg"] = 20
    assert near.band(table,**job)["readings"] is None
    job["lines"].append(job["lines"][0])
    try:
        near.band(table,**job)
    except ValueError as exc:
        assert "coherent" in str(exc)
    else:
        raise AssertionError("duplicate wavelength")

    from os_photonics.order_process import _window
    errors = dict(source="synthetic gain box",kind="synthetic",positive_A=1e-21,negative_A=2e-21,
                  lines=[dict(wavelength_nm=w,R=[dict(center_nm=center,A_per_absorbed_W=.04)],
                              T=[dict(center_nm=center,A_per_absorbed_W=.02)]) for w in (600,610)])
    bounded = near.calibrate(raw,**errors)
    expected = []
    for a,b,c,d,e,f in product((-1,1),repeat=6):
        x,y = 1e-20+a*1e-21,2e-20+b*2e-21
        for row,gain,r,t in zip(raw["lines"],(.5,.9),(c,d),(e,f)):
            faces = row["optical"]["faces"]
            front = faces["R"]["cell_absorbed_W"][0]*(gain+.04*r)
            rear = faces["T"]["cell_absorbed_W"][0]*(.4+.02*t)
            x += .8*front
            y += .1*front+rear
        expected.append([x,y,x-y,x+y])
    np.testing.assert_allclose(list(bounded["bounds"]["readings"].values()),
                               np.array([np.min(expected,axis=0),np.max(expected,axis=0)]).T,atol=0,rtol=1e-12)
    print(bounded["bounds"]["readings"])
    assert _window(bounded,"difference_A",[-2e-19,0])=="pass"
    assert _window(bounded,"difference_A",[-2e-19,float(p-m)])=="unresolved"
    assert _window(bounded,"difference_A",[0,1])=="fail"
    limited = dict(raw,positive=dict(raw["positive"],limit_A=float(p*1.001)))
    assert near.calibrate(limited,**errors)["status"]=="unresolved"

    # Independent polygon vertices for (.8±.3, .1±.5) and (0±.2, 1±.15).
    for line in errors["lines"]:
        line["R"][0]["collection"] = [.3,.5]
        line["T"][0]["collection"] = [.2,.15]
    ranges = near.calibrate(raw,**errors)
    front = [(x,y,g) for x,y in [(.5,0),(1,0),(.5,.5)] for g in (-.04,.04)]
    rear = [(x,y,g) for x,y in [(0,.85),(.15,.85),(0,1)] for g in (-.02,.02)]
    expected = []
    for cells in product(front,rear,front,rear):
        x,y = 1e-20,2e-20
        for i,(a,b,g) in enumerate(cells):
            faces = raw["lines"][i//2]["optical"]["faces"]
            z = faces["RT"[i%2]]["cell_absorbed_W"][0]*([.5,.4,.9,.4][i]+g)
            x,y = x+a*z,y+b*z
        expected.append([x,y,x-y,x+y])
    dark = np.array([1,2,3,3])*1e-21
    np.testing.assert_allclose(list(ranges["bounds"]["readings"].values()),
                               np.array([np.min(expected,axis=0)-dark,np.max(expected,axis=0)+dark]).T,
                               atol=0,rtol=1e-12)
    print(ranges["bounds"]["readings"])
    assert _window(ranges,"difference_A",[-2e-19,0])=="unresolved"
    errors["lines"][0]["T"][0]["collection"] = [0,-.01]
    try:
        near.calibrate(raw,**errors)
    except ValueError as exc:
        assert "collection" in str(exc)
    else:
        raise AssertionError("negative collection radius")
