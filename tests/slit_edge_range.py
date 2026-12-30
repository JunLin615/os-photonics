"""Quadratic angular field, exact profile moments and bilinear error."""
from itertools import product
from flint import arb,acb,ctx
from os_photonics.slit_edge_range import envelope

with ctx.workprec(224):
    # S1(mu) = mu^2 + mu from l=1 and l=2.
    model = dict(driven=[(acb(1)/3,acb(2)/3),(acb(0),acb(1)/5)],amplitude_tail=arb(0))
    options = dict(linear=(0,".3"),quadratic=(".2",0),limits_deg=(4,10))
    def mean(a,b,sign):
        x,d = sign*(a+b)/2,sign*(a-b)/2
        return x+x*x+(1+2*x)*d*acb(0,".1")+d*d*(arb(1)/3+arb(".4")/15)
    for sign in (-1,1):
        for width in (0,1):
            points,pad = envelope(model,errors_deg=(width,width),sign=sign,**options)
            assert pad>=0 and (width or pad<arb("1e-100"))
            def edges(angle):
                return [((angle+s*width)*arb.pi()/180).cos() for s in (-1,1)]
            x,y = edges(4),edges(10)
            for z,(a,b) in zip(points,product(x,y)):
                assert abs(z-mean(a,b,sign))<arb("1e-50")
            if width:
                avg = sum(points)/4
                gap = abs(avg-mean(sum(x)/2,sum(y)/2,sign))
                assert gap>0 and gap<pad
    for errors in ((-1,1),(3,3),(5,0)):
        try:
            envelope(model,errors_deg=errors,sign=1,**options)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid edge range")
