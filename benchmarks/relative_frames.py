"""Independent Jones propagation check of relative frame screening."""
from math import cos, radians, sin
from random import Random

from os_photonics.relative_frames import compare


def probe(alpha,beta,p,s):
    def turn(x,y,angle):
        a = radians(angle)
        return cos(a)*x+sin(a)*y,-sin(a)*x+cos(a)*y

    def stokes(x,y):
        x,y = turn(x,y,-alpha)
        x,y = turn(p*x,s*y,beta)
        z = x*y.conjugate()
        return [abs(x)**2+abs(y)**2,abs(x)**2-abs(y)**2,2*z.real,2*z.imag]

    def column(a,b):
        return [x-y for x,y in zip(stokes(*a),stokes(*b))]
    first = stokes(1,0)
    second = stokes(0,1)
    total = first[0]+second[0]
    u = column((1,1),(1,-1))
    v = column((1,-1j),(1,1j))
    return [(first[0]-second[0])/total,(first[1]+second[1])/total,
            u[2]/(2*total),v[3]/(2*total),v[2]/(2*total),u[3]/(2*total)]


if __name__=="__main__":
    rand = Random(1001)
    for i in range(60):
        shift = 90 if i%2 else 0
        alpha,beta = (rand.uniform(-40,40)+shift for _ in range(2))
        rows = [probe(alpha,beta,.8,complex(.2,rand.uniform(-.5,.5))) for _ in range(2)]
        out = compare(source="synthetic Jones",spectra=rows,entry_error=1e-12)
        assert out["status"]=="not_excluded"
        lo,hi = out["relative_outer_deg"][-1]
        angle = abs(alpha-beta)
        assert lo<=angle<=hi and hi-lo<1e-5
    print("60 independently rotated Jones pairs inside relative roll bounds")
