"""Constant and linear moments of a finite polar receiver."""
from math import cos, sin, hypot


def harmonic(h,theta,slope,first=False):
    """Value, derivative in harmonic angle, and amplitude bound."""
    even = 0. if first else (sin(h)/h if h else 1.)
    odd = 0.
    if slope or first:
        j = h*(1/3-h*h*(1/30-h*h/840)) if abs(h)<.01 else (sin(h)/h-cos(h))/h
        odd = -j*(1. if first else slope)
    c,s = cos(theta),sin(theta)
    return even*c+odd*s,odd*c-even*s,hypot(even,odd)
