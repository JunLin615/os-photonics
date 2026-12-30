"""Spatial quadrature of signed z flux for a Cartesian angular product."""
import numpy as np


def integrate(*, wavelength_nm, u, v, amplitudes, center_nm, size_nm, angle_rad,
              order, panel_nm):
    """Split the rotated rectangle into vertical chords between corner abscissas."""
    u, v = np.asarray(u, float), np.asarray(v, float)
    f = np.asarray(amplitudes, complex)
    cx, cy = center_nm
    width, height = size_nm
    if (u.ndim != 1 or v.ndim != 1 or not u.size or not v.size
            or f.shape != (u.size, v.size, 4) or type(order) is not int or order <= 0
            or not all(0 < q < np.inf for q in (width,height,wavelength_nm,panel_nm))
            or not all(np.isfinite(q).all() for q in (cx,cy,angle_rad,u,v,f))
            or np.max(abs(u))**2+np.max(abs(v))**2 >= 1):
        raise ValueError("invalid product spectrum, quadrature or geometry")
    c, s = np.cos(angle_rad), np.sin(angle_rad)
    vertices = np.array([[1,1],[-1,1],[-1,-1],[1,-1]])*[width/2,height/2]
    vertices = vertices@np.array([[c,s],[-s,c]])
    edges = list(zip(vertices,np.roll(vertices,1,axis=0)))
    nodes, weights = np.polynomial.legendre.leggauss(order)

    def rule(length):
        n = int(np.ceil(length/panel_nm))
        return ((np.arange(n)[:,None]+(nodes+1)/2)/n).ravel(), np.tile(weights/(2*n),n)

    # Remove common carrier before summing. Flux is unchanged.
    k = 2j*np.pi/wavelength_nm
    u, v = u-u.mean(), v-v.mean()
    total = area = 0.
    cuts = np.unique(vertices[:,0])
    for left, right in zip(cuts,cuts[1:]):
        active = [(a,b) for a,b in edges if min(a[0],b[0]) <= left and max(a[0],b[0]) >= right]
        if len(active) != 2:
            raise ArithmeticError("unresolved vertical chord")
        t, wx = rule(right-left)
        x = left+(right-left)*t
        y = [a[1]+(b[1]-a[1])*((x-a[0])/(b[0]-a[0])) for a,b in active]
        lo, dy = np.minimum(*y), abs(y[0]-y[1])
        q, wy = rule(max(dy))
        along = np.exp(k*(x[:,None]+cx)*u)@f.reshape(len(u),-1)
        for start in range(0,len(x),32):
            block = slice(start,start+32)
            ys = cy+lo[block,None]+dy[block,None]*q
            wave = np.exp(k*ys[:,:,None]*v)
            ex, ey, hx, hy = np.moveaxis(wave@along[block].reshape(-1,len(v),4),2,0)
            mass = wx[block]*dy[block]*(right-left)
            area += mass.sum()
            total += mass@((ex*hy.conj()-ey*hx.conj()).real@wy)
    if not np.isfinite(total) or not np.isclose(area,width*height,rtol=1e-10,atol=0):
        raise ArithmeticError("unresolved flux or area")
    return float(total)
