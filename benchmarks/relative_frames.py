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


def verify(w,rows,errors):
    from math import sqrt
    alpha,beta = w["angles_deg"]
    assert len(w["models"])==len(rows)==len(errors)
    for model,row,error in zip(w["models"],rows,errors):
        d,f,z = model["diagonal"]
        a = sqrt((1+d)/2)
        b = complex(z,f)/(2*a)
        c = sqrt(max(0.,(1-d)/2-abs(b)**2))
        weight = a*a+abs(b)**2
        first = probe(alpha,beta,a,b)
        second = probe(alpha,beta,0,c) if c else [0]*6
        replay = [weight*x+c*c*y for x,y in zip(first,second)]
        assert max(abs(x-y) for x,y in zip(row,replay))<=error+2e-14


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

    # Independently realize each post-hoc witness with two incoherent Jones
    # modes, including their relative reflected powers before normalization.
    from pathlib import Path
    from os_photonics.relative_frames import compatible
    samples = []
    for suffix in ("","_45"):
        data = Path(__file__).parents[1]/"examples"/("res2_s5"+suffix+".txt")
        rows = [[float(x) for x in row.split()[1:]] for row in data.read_text().splitlines()[1:]]
        samples.append(rows)
        error = .0007666734540647964
        result = compatible(source="T. J. Antosiewicz, Zenodo 6205431, synthetic reference",
                            spectra=rows,entry_error=error,crossed_reference=[.005,.01])
        w = result["witness"]
        alpha,beta = w["angles_deg"]
        assert .005<=sin(radians(alpha-beta))**2<=.01
        verify(w,rows,[error]*len(rows))
    print("10 conditional two-mode replays within entry budget plus 2e-14 roundoff")

    from os_photonics.frame_transfer import transfer
    for span in ([0,1],[.026,.03]):
        result = transfer(source="T. J. Antosiewicz, Zenodo 6205431, post-hoc",
                          training=samples[0],targets=samples[1],training_error=error,
                          crossed_reference=span)
        verify(result["witness"],samples[0]+samples[1],[error]*5+[result["target_entry"][1]]*5)
    print("20 two-mode replays of shared calibration across incidence sets")
