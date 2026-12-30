"""Revisit the local D510 plate with one unknown thickness. #7 8235954019."""
import json
from math import erf
import numpy as np
from robust_dichroic import receiver_case, integrated_power
from os_photonics.common_plate import channel, response, scan


def prepare(nodes):
    spec = receiver_case(510, nodes)
    x = (2*np.arange(nodes)+1)/nodes-1
    spots = [np.exp(-2*((x-u)/.3)**2)*2/nodes*np.sqrt(2/np.pi)/.3*erf(2*np.sqrt(2))
             for u in (-.7,.7)]
    layers = spec["layers"]
    d = np.outer(1+.01*x,[layer["thickness_nm"] for layer in layers])
    result = []
    for ray, eta, left in zip(spec["samples"], (.8,.4,.2), (1,.5,0)):
        w = ray["wavelength_nm"]
        indices = []
        for layer in layers:
            grid = np.array(layer["n"]["samples"])
            indices.append(np.interp(w,grid[:,0],grid[:,1]))
        weights = (left*spots[0]+(1-left)*spots[1])*w*eta
        line = channel(wavelength_nm=w, angle_deg=ray["angle_deg"], polarization=ray["polarization"],
                       substrate_n=spec["substrate_n"], indices=indices, thickness_nm=d,
                       electron_weights=weights)
        result.append(line)
    return result


def check(nodes):
    spec = receiver_case(510, nodes)
    lines = prepare(nodes)
    depths = np.arange(500000,500101,10)
    truth = []
    for ray, eta, left in zip(spec["samples"], (.8,.4,.2), (1,.5,0)):
        truth.append([eta*ray["wavelength_nm"]*sum(f*integrated_power(510,ray,x,h,nodes)
                      for x,f in ((-.7,left),(.7,1-left))) for h in depths])
    actual = np.array([response(line,depths)[0] for line in lines])
    residual = abs(actual[0]/actual.sum(0)-np.array(truth)[0]/np.sum(truth,0))
    assert residual.max() <= 1e-10
    for panels in (128,2048):
        box = scan(target=lines[0], others=lines[1:], thickness_nm=[500000,500100],
                   panels=panels, ceiling=.08)
        if box["status"] != "bounded":
            yield dict(nodes=nodes, panels=panels, **box)
            continue
        lengths = np.diff(box["depths_nm"])
        yield dict(nodes=nodes, panels=panels, residual=residual.tolist(),
                   minimum=box["minimum"], maximum=box["maximum"],
                   within_nm=lengths[box["within"]].sum(), above_nm=lengths[box["above"]].sum(),
                   unresolved_nm=lengths[~(box["above"]|box["within"])].sum())


if __name__ == "__main__":
    for count in (128,256):
        for row in check(count):
            print(json.dumps(row, allow_nan=False))
