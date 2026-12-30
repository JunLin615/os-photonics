"""Four-step quadrature transfer with two known independent complex inputs."""
from math import sqrt
from .slit_reference import _disk


def calibrate(axes,risk,source):
    """Return a disk reader and diagnostics. The two calibration fields are 1,i."""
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
