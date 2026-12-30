"""Field masks for piecewise constant coherent pilot illumination."""
from .complex_gain import _real


def cells(*, edges, error, modulus_cap, lipschitz=None):
    """Return mask amplitudes and two absolute integral defects before normalization."""
    if (len(edges)<2 or edges[0]!=-1 or edges[-1]!=1 or len(error)!=2
            or _real(modulus_cap)<=0 or any(_real(x)<0 for x in error)
            or (lipschitz is not None and _real(lipschitz)<0)):
        raise ValueError("expected partition of [-1,1], positive cap and nonnegative errors")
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
    fabrication = [e*modulus_cap for e in error]
    return dict(amplitudes=masks,discretization=defect,fabrication=fabrication,
                total=[p+q for p,q in zip(defect,fabrication)])
