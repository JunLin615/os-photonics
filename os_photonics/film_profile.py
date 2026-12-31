"""Bilinear irradiance integrals in tile coordinates, ordered 1, u, v, uv."""
from math import asin, fsum, hypot, sqrt
from .finite_aperture import _number


def ellipses(rows, x, y):
    """Outer ellipse and disjoint cutouts, with a conservative clearance check."""
    boxes = []
    for cx,cy,rx,ry in rows:
        if not all(map(_number,(cx,cy,rx,ry))) or min(rx,ry)<=0:
            raise ValueError("finite positive semiaxes required")
        a,b,c,d = cx-rx,cx+rx,cy-ry,cy+ry
        if not (x[0]<=a<b<=x[-1] and y[0]<=c<d<=y[-1]):
            raise ValueError("ellipse outside grid or unresolved radii")
        if boxes:
            X,Y,R,S = rows[0]
            if (hypot((cx-X)/R,(cy-Y)/S)+max(rx/R,ry/S)>=1 or
                    any(a<r and l<b and c<t and s<d for l,r,s,t in boxes[1:])):
                raise ValueError("require interior holes with separate bounding boxes")
        boxes.append((a,b,c,d))
    if not boxes:
        raise ValueError("empty ellipse list")
    return rows


def _clip(row, rect):
    cx,cy,rx,ry = row
    l,r,b,t = rect
    x0,x1 = max(-1.,(l-cx)/rx),min(1.,(r-cx)/rx)
    y0,y1 = (b-cy)/ry,(t-cy)/ry
    if x1<=x0 or y1<=-1 or y0>=1:
        return (0.,)*4
    cuts = {x0,x1}
    for y in (y0,y1):
        if abs(y)<1:
            h = sqrt(1-y*y)
            cuts.update(x for x in (-h,h) if x0<x<x1)

    def primitive(x,sign,flat):
        # Integrate y, x*y, y²/2, x*y²/2 at either a chord or an arc.
        if flat is not None:
            return x*flat,x*x*flat/2,x*flat**2/2,x*x*flat**2/4
        h = sqrt(1-x*x)
        return sign*(asin(x)+x*h)/2,-sign*h**3/3,(x-x**3/3)/2,x*x/4-x**4/8

    acc = [[] for _ in range(4)]
    edges = sorted(cuts)
    for a,z in zip(edges,edges[1:]):
        h = sqrt(1-((a+z)/2)**2)
        if min(y1,h)<=max(y0,-h):
            continue
        for sign,flat in [(1,y1 if y1<h else None),(-1,y0 if y0>-h else None)]:
            for col,p,q in zip(acc,primitive(a,sign,flat),primitive(z,sign,flat)):
                col.append(sign*(q-p))
    A,X,Y,Z = map(fsum,acc)
    u,v = (cx-l)/(r-l),(cy-b)/(t-b)
    s,w = rx/(r-l),ry/(t-b)
    return tuple(rx*ry*k for k in (A,u*A+s*X,v*A+w*Y,u*v*A+s*v*X+u*w*Y+s*w*Z))


def curved(rows, rect):
    pieces = [_clip(row,rect) for row in rows]
    return [outer-fsum(holes) for outer,*holes in zip(*pieces)]


def polygon(piece,rect):
    if piece.geom_type!="Polygon":
        if hasattr(piece,"geoms"):
            return [fsum(c) for c in zip(*(polygon(g,rect) for g in piece.geoms))]
        return (0.,)*4
    l,r,b,t = rect
    acc = [[] for _ in range(4)]
    for i,ring in enumerate([piece.exterior,*piece.interiors]):
        points = [((x-l)/(r-l),(y-b)/(t-b)) for x,y in ring.coords]
        scale = (r-l)*(t-b)*(1 if ring.is_ccw==(i==0) else -1)
        for (u,v),(s,w) in zip(points,points[1:]):
            area = scale*(u*w-v*s)/2
            for col,k in zip(acc,(1,(u+s)/3,(v+w)/3,((u+s)*(v+w)+u*v+s*w)/12)):
                col.append(area*k)
    return [fsum(c) for c in acc]


def integrate(nodes,nx,ny,moments):
    if len(nodes)!=nx*ny or any(not _number(d) or d<0 for d in nodes):
        raise ValueError("nonnegative relative irradiance at every grid vertex required")
    weights = []
    for i,(area,x,y,z) in enumerate(moments):
        j = i+i//(nx-1)
        weights.append(fsum((nodes[j]*(area-x-y+z),nodes[j+1]*(x-z),
                             nodes[j+nx]*(y-z),nodes[j+nx+1]*z)))
    if any(w<0 for w in weights):
        raise ValueError("negative illumination integral, check geometric precision")
    return weights
