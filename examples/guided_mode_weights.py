"""Propose thermal comparison weights. The independent Arb check decides validity."""
import numpy as np
from scipy.optimize import linprog


def propose():
    rf = 101e-9/(1.5*1e-8)
    cf = 101e-9*1.7e6*1e-8
    tau = cf*(rf/2+110)+.5e-4
    j = np.arange(10)
    v = (2*j+1)*np.pi/2*np.where(j%2, 1., .997)
    rates = v*v/1e-4
    u = np.sqrt(rates*rf*cf)
    flux = u*np.sin(u)/rf
    top = np.cos(u)-10*flux
    x = np.linspace(0., 1., 1025)
    angles = x[:, None]*v
    support = top*np.cos(angles)-100*flux*np.sin(angles)/v
    matrix = np.vstack([np.cos(u), support])
    target = np.r_[1., (100/110)*(1-x)]
    row = linprog(np.exp(-rates*tau/8), -matrix, -(target+.001))
    if not row.success:
        raise RuntimeError(row.message)
    return [round(a*10**8) for a in row.x]


if __name__ == "__main__":
    print(propose())
