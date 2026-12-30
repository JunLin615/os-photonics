"""Four-step quadrature transfer with two known independent complex inputs."""
from math import sqrt
from .slit_reference import _disk


def calibrate(axes,risk,source):
    """Return a disk reader and diagnostics. The two calibration fields are 1,i."""
    if "end" in axes:
        return _bracket(axes,risk,source)
    if set(axes)!={"real","imag","stable"} or axes["stable"] is not True:
        return None,dict(reason="require stable common axes")
    a,da = _disk(axes["real"],risk,source)
    b,db = _disk(axes["imag"],risk,source)
    # Real 2x2 matrix with complex columns a,b. Its largest singular
    # value is the sum of moduli of the direct and conjugate coefficients.
    largest = (abs(a-1j*b)+abs(a+1j*b))/2
    det = (a.conjugate()*b).imag
    least = abs(det)/largest if largest else 0.
    defect = sqrt(da*da+db*db)
    report = dict(sigma_min=least,operator_error=defect,column_errors=[da,db])
    if least<=defect:
        return None,dict(report,reason="axis calibration may be singular")

    def read(frame):
        y,dy = _disk(frame,risk,source)
        x = complex((y.conjugate()*b).imag,(a.conjugate()*y).imag)/det
        # ||A (x_true-x)|| <= dy + ||A-A_hat|| ||x||.
        return x,(dy+defect*abs(x))/(least-defect)

    return read,report


class _Transfer:
    """Complex center + two shared unit-disk terms + independent remainder."""
    def __init__(self,z,a=0j,b=0j,rem=0.):
        self.z,self.a,self.b,self.rem = z,a,b,rem

    def radius(self):
        return abs(self.a)+abs(self.b)+self.rem

    def __add__(self,other):
        return _Transfer(self.z+other.z,self.a+other.a,self.b+other.b,self.rem+other.rem)

    def scale(self,w):
        return _Transfer(w*self.z,w*self.a,w*self.b,abs(w)*self.rem)

    def __mul__(self,other):
        x = self.scale(other.z)
        return _Transfer(x.z,x.a+self.z*other.a,x.b+self.z*other.b,
                         x.rem+abs(self.z)*other.rem+self.radius()*other.radius())

    def __truediv__(self,other):
        # Q-Q0 = (X-Q0 Y)/Y. Linearize the denominator only in
        # this zero-centered residual to retain cancellations.
        span = abs(other.z)-other.radius()
        if span<=0:
            raise ZeroDivisionError("shared denominator disk includes zero")
        q = self.z/other.z
        r = self+other.scale(-q)
        t = r.scale(1/other.z)
        return _Transfer(q,t.a,t.b,t.rem+t.radius()*other.radius()/span)


def shared_reader(read,report):
    """Preserve the two column defects in every corrected frame."""
    if hasattr(read,"shared"):
        return read.shared
    s = report["sigma_min"]
    E = report["operator_error"]
    da,db = report["column_errors"]

    def transfer(frame):
        x,e = read(frame)
        # Ahat(x_true-x) = noise - Delta A x - Delta A (x_true-x).
        # The independent term (dy + E e)/s equals e - E |x|/s.
        return _Transfer(x,x.real*da/s,x.imag*db/s,max(0.,e-E*abs(x)/s))

    return transfer


def shared_radius(read,report,pilot,center,rows,channels,drift,point):
    """Bound the full normalized projection with the same calibration columns."""
    transfer = shared_reader(read,report)
    blocks = {}
    norm = 0.
    for row,channel in zip(rows,channels):
        name = row["group"] if center is not None else None
        w = complex(*row["weight"])
        norm += abs(w)
        value = transfer({k:v for k,v in channel.items() if k!="weight"})
        blocks[name] = blocks.get(name,_Transfer(0j))+value.scale(w)
    total = _Transfer(0j)
    try:
        for name,value in blocks.items():
            if center is not None:
                value = value/transfer(center["blocks"][name])
            total = total+value/_Transfer(1.,rem=drift)
        if center is not None:
            total = total*transfer(center["pilot"])
        result = total.scale(1/norm)/transfer(pilot[0])
        return result.radius()+abs(result.z-point)
    except ZeroDivisionError:
        # The ordinary channelwise comparison may still have a safe denominator.
        return None


class _Maps:
    """Independent endpoint disks acted on by real-linear maps p*z + q*conj(z)."""
    def __init__(self,pairs):
        self.pairs = pairs

    def __abs__(self):
        return sum(abs(p)+abs(q) for p,q in self.pairs)

    def __mul__(self,w):
        return _Maps([(w*p,w*q) for p,q in self.pairs])

    __rmul__ = __mul__

    def __add__(self,other):
        if other==0:
            return self
        if not isinstance(other,_Maps):
            return NotImplemented
        return _Maps([(p+r,q+s) for (p,q),(r,s) in zip(self.pairs,other.pairs)])

    __radd__ = __add__


def _bracket(axes,risk,source):
    """Column calibrations at both ends and optionally the midpoint."""
    from .complex_gain import _real
    quadratic = "middle" in axes
    extra = {"middle","third"} if quadratic else {"curvature"}
    sides = [axes,axes["end"]]
    if quadratic:
        sides.append(axes["middle"])
    if (set(axes)!={"real","imag","end"}|extra
            or any(set(v)!={"real","imag"} for v in sides[1:])):
        raise ValueError("expected bracketing axes and derivative bound")
    key = "third" if quadratic else "curvature"
    derivative = axes[key]
    if _real(derivative)<0:
        raise ValueError("expected nonnegative response derivative bound")
    pairs = [[_disk(side[k],risk,source) for k in ("real","imag")] for side in sides]
    (a,_),(b,_) = pairs[0]
    (c,_),(d,_) = pairs[1]

    def norm(x,y):
        return (abs(x-1j*y)+abs(x+1j*y))/2
    mid = norm(a+c,b+d)
    # Uniform guard via Weyl around the midpoint and ||A''|| t(1-t)/2.
    least = (abs(((a+c).conjugate()*(b+d)).imag)/mid-norm(c-a,d-b))/2 if mid else 0.
    columns = [[da,db] for (_,da),(_,db) in pairs]
    errors = [sqrt(u*u+v*v) for u,v in columns]
    if quadratic:
        # P(t) = linear(t) + 4t(1-t) (middle - endpoint mean).
        # Max Lagrange weight 1-norm is 5/4. Max |t(t-1/2)(t-1)| is 1/(12√3).
        (m,_),(n,_) = pairs[2]
        least -= norm(m-(a+c)/2,n-(b+d)/2)
        defect = 1.25*max(errors)+derivative/(72*sqrt(3))
    else:
        defect = max(errors)+derivative/8
    report = dict(sigma_min_lower=least,operator_error=defect,column_errors=columns)
    report[key] = derivative
    if least<=defect:
        return None,dict(report,reason="interpolated axes may be singular")

    def transfer(frame):
        f = dict(frame)
        t = _real(f.pop("time",None))
        if not 0<=t<=1:
            raise ValueError("expected frame time in [0,1]")
        y,dy = _disk(f,risk,source)
        if quadratic:
            weights = [(1-t)*(1-2*t),t*(2*t-1),4*t*(1-t)]
            bend = derivative*t*(1-t)*abs(t-.5)/6
        else:
            weights = [1-t,t]
            bend = derivative*t*(1-t)/2
        u,v = [sum(w*side[k][0] for w,side in zip(weights,pairs)) for k in (0,1)]
        det = (u.conjugate()*v).imag
        s = abs(det)/norm(u,v)
        # Columns of inverse map, and equivalent direct/conjugate pair.
        r,h = complex(v.imag,-u.imag)/det,complex(-v.real,u.real)/det
        x = r*y.real+h*y.imag
        E = sum(abs(w)*e for w,e in zip(weights,errors))+bend
        e = (dy+E*abs(x))/(s-E)
        def column(w,k):
            spans = [weight*side[k] for weight,side in zip(weights,columns)]
            return _Maps([(-z*w*(r-1j*h)/2,-z*w*(r+1j*h)/2)
                          for z in spans])
        # Ahat (x_true - x) = noise - Delta A x - Delta A (x_true - x).
        shared = _Transfer(x,column(x.real,0),column(x.imag,1),
                           (dy+bend*abs(x)+E*e)/s)
        return shared,e

    def read(frame):
        value,e = transfer(frame)
        return value.z,e
    read.shared = lambda frame: transfer(frame)[0]
    return read,report
