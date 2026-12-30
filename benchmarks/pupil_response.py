"""Translation of calibrated filters, #7 comment 8225158352."""
import numpy as np
from os_photonics.pupil_response import candidate,coefficients
from os_photonics.analyzer_axis import compare
from pupil_roll import calibration

offsets = [-24,-8,8,24]
grid = [505,516,523.5,535,539.5,540.8,550,559]
values = [.1,.12,.075,.12,.9,.95,.25,.1]
center = [530.75,533.25]
nodes,weights = np.polynomial.legendre.leggauss(5)


def reference(z,eff):
    knots = np.array(offsets)+z
    integrals = np.zeros(len(knots))
    cuts = sorted(set(knots)|{x for x in grid if knots[0]<x<knots[-1]})
    for x,y in zip(cuts,cuts[1:]):
        wl = (x+y)/2+nodes*(y-x)/2
        signal = np.interp(wl,grid,eff)*wl*weights*(y-x)/2
        for i,hat in enumerate(np.eye(len(knots))):
            integrals[i] += signal@np.interp(wl,knots,hat)
    return integrals/[8,16,16,8]


if __name__=="__main__":
    centers = sorted(set(np.linspace(*center,501))|{x-y for x in grid for y in offsets if center[0]<x-y<center[1]})
    options = dict(offsets_nm=offsets,center_nm=center)
    curves = []
    for eff in (values,values[::-1]):
        curve = [[x,v-.005,v+.005] for x,v in zip(grid,eff)]
        curves.append(curve)
        samples = [[reference(z,np.array(eff)+delta) for z in centers] for delta in (-.005,.005)]
        low,high = np.min(samples[0],axis=0),np.max(samples[1],axis=0)
        for panels in (1,4):
            lower,upper = np.array(coefficients(**options,curve=curve,panels=panels)).T
            slack = np.r_[low-lower,upper-high]
            print(panels,slack.min(),slack.max())
            assert min(slack)>=-1e-9
            if panels==4:
                assert max(slack)<=.01
        try:
            coefficients(**options,curve=curve[1:])
        except ValueError:
            pass
        else:
            raise AssertionError("incomplete calibration accepted")
    alignment,_ = calibration(-36)
    audit = dict(offsets_nm=offsets,bands=["core","blue","red"],alignment=compare(**alignment),
                 visibility=[.975,.985],mixture_axes=[[1,0,0],[-1,0,0]])
    outside = dict(blue=[[285.12,290.88],[47.52,48.48]],red=[[54.648,55.752],[478.17,487.83]])
    trial = candidate(result=dict(spectrum=audit,center_nm=center),id="curve",analyzer_quv=[0,1,0],
                      T_curve=curves[0],C_curve=curves[1],outside_nm=outside,gain_ratio=[.995,1.005],panels=4)
    for z in centers:
        p = .99*np.cos(np.radians(45-36))**2+.01*np.sin(np.radians(45-36))**2
        for g in (.995,1.005):
            t = np.r_[np.repeat(reference(z,values),2)*np.tile([p,1-p],4),288,55.2]*g
            c = np.r_[np.repeat(reference(z,values[::-1]),2)*np.tile([1-p,p],4),48,483]
            for key,truth in zip("TC",(t,c)):
                bounds = np.array(trial[key])
                assert np.all(bounds[:,0]<=truth) and np.all(truth<=bounds[:,1])
