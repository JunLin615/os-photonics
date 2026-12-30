"""Constant and linear moments of a finite polar receiver."""
from math import cos, sin


def _transform(h,slope,first):
    even = 0. if first else (sin(h)/h if h else 1.)
    moment = h*(1/3-h*h*(1/30-h*h/840)) if abs(h)<.01 else (sin(h)/h-cos(h))/h
    if first==2:
        return (1/3-h*h*(1/10-h*h*(1/168-h*h/6480)) if abs(h)<.05
                else sin(h)/h-2*moment/h)
    return complex(even,moment*(1. if first else slope))


def harmonic(h,theta,slope,first=False,phase=0.):
    """Return harmonic value, derivative in harmonic angle and a common cap."""
    positive = _transform(phase+h,slope,first)
    negative = _transform(phase-h,slope,first)
    even = (positive+negative)/2
    odd = 1j*(positive-negative)/2
    c,s = cos(theta),sin(theta)
    return even*c+odd*s,odd*c-even*s,(abs(positive)+abs(negative))/2
