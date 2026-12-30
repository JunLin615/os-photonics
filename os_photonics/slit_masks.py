"""Field masks for piecewise constant coherent pilot illumination."""
from .complex_gain import _real


def _pairs(edges,curvature):
    """Two equal neighboring cells per patch. Match constant and affine fields."""
    if len(edges)%2!=1 or curvature is None or _real(curvature)<0:
        raise ValueError("expected cell pairs and nonnegative curvature")
    masks = []
    defect = [0.,0.]
    for i in range(0,len(edges)-1,2):
        a,c,b = map(_real,edges[i:i+3])
        if not a<c<b or a+b!=2*c:
            raise ValueError("paired cells must have equal positive widths")
        h = b-c
        for sign in (-1,1):
            masks.append([float(c+sign*2*h/3),float(c*c+h*h/3+sign*4*c*h/3)])
        # Integrate absolute second-order Peano kernels on [-h,h].
        # Include the normalized measure dx/2 and the 2c*x cross term.
        odd = curvature*float(h**4/72)
        defect[0] += odd
        defect[1] += 2*float(abs(c))*odd+curvature*float(2*h**5/45)
    return masks,defect


def cells(*, edges, error, modulus_cap, lipschitz=None, layout="mean", curvature=None):
    """Return mask amplitudes and two absolute integral defects before normalization."""
    if (len(edges)<2 or edges[0]!=-1 or edges[-1]!=1 or len(error)!=2
            or _real(modulus_cap)<=0 or any(_real(x)<0 for x in error)
            or (lipschitz is not None and _real(lipschitz)<0)):
        raise ValueError("expected partition of [-1,1], positive cap and nonnegative errors")
    if layout=="paired":
        if lipschitz is not None:
            raise ValueError("paired masks use a curvature bound")
        masks,defect = _pairs(edges,curvature)
    elif layout=="mean" and curvature is None:
        masks,defect = _means(edges,lipschitz,modulus_cap)
    else:
        raise ValueError("use mean with optional lipschitz or paired with curvature")
    fabrication = [e*modulus_cap for e in error]
    return dict(amplitudes=masks,discretization=defect,fabrication=fabrication,
                total=[p+q for p,q in zip(defect,fabrication)])


def _means(edges,lipschitz,modulus_cap):
    a = _real(edges[0])
    masks = []
    peak = [0.,0.]
    smooth = [0.,0.]
    for endpoint in edges[1:]:
        b = _real(endpoint)
        if b<=a:
            raise ValueError("mask edges must strictly increase")
        masks.append([float((a+b)/2),float((a*a+a*b+b*b)/3)])
        width = float(b-a)
        for k,rate in enumerate((1.,2*float(max(abs(a),abs(b))))):
            # Sup deviation of a Lipschitz field mask from its cell mean.
            peak[k] = max(peak[k],rate*width/2)
            if lipschitz is not None:
                # Covariance bound L_mask L_W Var(x), times cell mass.
                smooth[k] += rate*lipschitz*width**3/24
        a = b
    defect = [p*modulus_cap for p in peak]
    if lipschitz is not None:
        defect = [min(p,q) for p,q in zip(defect,smooth)]
    return masks,defect
