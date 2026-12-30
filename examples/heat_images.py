"""Independent Gaussian image integral for the first synchronous box."""
import json
import sys
import numpy as np
from scipy.special import ndtr
from heat_protocol import inputs, GATES, HISTORY, source, L, boxes


def integrate(row, order, images):
    v = source(row, 1)
    box = boxes(row["target"], row["axis"] == "z")[1][0]/L
    x, w = np.polynomial.legendre.leggauss(order)
    axes = [np.unique(r, return_inverse=True) for r in (v["points_m"]/L+.5).T]

    def mean(age):
        std = np.sqrt(2*age)
        product = np.ones_like(v["power_W"])
        for i, ((lo, hi), (pos, idx)) in enumerate(zip(box, axes)):
            result = np.zeros_like(pos)
            for j in range(-images, images+1):
                parity = -1 if i == 2 and j % 2 else 1
                for sign in (-1, 1):
                    point = 2*j+sign*pos
                    if point.min() > hi+10*std or point.max() < lo-10*std:
                        continue
                    mass = ndtr((hi-point)/std)-ndtr((lo-point)/std)
                    result += parity*(sign if i == 2 else 1)*mass
            product *= result[idx]/(hi-lo)
        return product@v["power_W"]/L

    def gate(near, far, delay, width):
        # Convolve two rectangles in age. Integrate between slope changes
        # on a log scale to resolve the youngest packets.
        edges = sorted({near, far, near+width, far+width})
        total = 0.
        for a, b in zip(edges, edges[1:]):
            left, right = np.log([a+delay, b+delay])
            h = (right-left)/2
            for age, weight in zip(np.exp(left+h*(1+x)), w):
                t = age-delay
                f = (min(far, t)-max(near, t-width))/width if width else 1.
                total += h*weight*age*f*mean(age)
        return total

    return {label: [sum(g*gate(a, b, *window) for a, b, g in pulses) for window in GATES]
            for label, pulses in HISTORY.items()}


if __name__ == "__main__":
    with open(sys.argv[1]) as stream:
        reference = {(r["axis"], r["history"]): np.array(r["reference_K"])[:, 0]
                     for r in map(json.loads, stream) if r["profile"] == "coarse"}
    for row in inputs():
        if not all((row["axis"], k) in reference for k in HISTORY):
            raise ValueError("missing spectral reference for axis")
        axis = row["axis"]
        for order, images in ((8, 2), (14, 3)):
            for key, readings in integrate(row, order, images).items():
                gap = abs(reference[axis, key]-readings)
                print(json.dumps(dict(axis=axis, history=key, order=order, images=images,
                                      readings_K=readings, error_K=gap.tolist(),
                                      passed=bool(max(gap) <= 1e-13)), allow_nan=False), flush=True)
