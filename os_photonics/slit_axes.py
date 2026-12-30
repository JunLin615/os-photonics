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
    report = dict(sigma_min=least,operator_error=defect)
    if least<=defect:
        return None,dict(report,reason="axis calibration may be singular")

    def read(frame):
        y,dy = _disk(frame,risk,source)
        x = complex((y.conjugate()*b).imag,(a.conjugate()*y).imag)/det
        # ||A (x_true-x)|| <= dy + ||A-A_hat|| ||x||.
        return x,(dy+defect*abs(x))/(least-defect)

    return read,report
