"""Geometric visibility of emitter samples through a moved sensor mesh."""
from math import hypot

from .aperture_path import _basis, _dot
from .finite_aperture import _number


def _sub(x,y):
    return [a-b for a,b in zip(x,y)]


def _cross(a,b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def visibility(path, nodes_m, triangles, displacement_m, clearance_m):
    if not _number(clearance_m) or clearance_m<0:
        raise ValueError("supply nonnegative segment endpoint clearance in m")
    frame = (path["steps"][-2]["frame"] if len(path["steps"])>1 else path["frame"])
    axes = _basis(frame)
    points = []
    for node,delta in zip(nodes_m,displacement_m):
        shifted = [(x+d)*1e9-o for x,d,o in zip(node,delta,frame["origin_nm"])]
        points.append([_dot(shifted,axis) for axis in axes])
    faces = []
    for i,j,k in triangles:
        a,b,c = points[i],points[j],points[k]
        u,v = _sub(b,a),_sub(c,a)
        if not hypot(*_cross(u,v)):
            raise ValueError("collapsed occluding triangle")
        faces.append((a,b,c))
    counts = dict(tested=0,blocked=0,clearance_m=clearance_m)

    def visible(x,y,target):
        counts["tested"] += 1
        start = [x,y,0.]
        direction = _sub(target,start)
        margin = clearance_m*1e9/hypot(*direction)
        if margin >= .5:
            raise ValueError("endpoint clearance consumes the propagation segment")
        # Project along the propagation segment. Reversing a shared edge
        # then negates exactly the same determinant, avoiding diagonal cracks.
        sx,sy = direction[0]/direction[2],direction[1]/direction[2]

        def project(p):
            return p[0]-x-sx*p[2], p[1]-y-sy*p[2]

        def edge(p,q):
            return p[0]*q[1]-q[0]*p[1]

        for a,b,c in faces:
            pa,pb,pc = project(a),project(b),project(c)
            weights = edge(pb,pc),edge(pc,pa),edge(pa,pb)
            if min(weights)<0<max(weights) or not any(weights):
                continue
            t = _dot(weights,(a[2],b[2],c[2]))/sum(weights)/direction[2]
            if margin < t < 1-margin:
                counts["blocked"] += 1
                return False
        return True

    return visible,counts
