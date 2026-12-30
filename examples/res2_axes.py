"""Six reported ReS2 elements. Attribution and limitations in docs/res2.md."""
from pathlib import Path
from os_photonics.partial_mueller import axis_test
from os_photonics.reflected_mueller import rotate


def check(rows,source="synthetic"):
    return axis_test(spectra=rows,source=source)


if __name__=="__main__":
    # A rotated diagonal retarder with unequal port frames, then a
    # vertical direction (zero input Q projection) and a zero matrix of pairs.
    diagonal = [[1.,.6,0,0],[.6,1.,0,0],[0,0,0,.8],[0,0,-.8,0]]
    for angle in (7.,45.,70.):
        m = rotate(diagonal,angle,-11.)
        six = [m[0][1],m[1][0],m[2][2],m[3][3],m[2][3],m[3][2]]
        test = check([six,[0.]*6])
        assert test["rank_l2"]<1e-13 and test["rank_entry"][1]<1e-13
    unit = check([[1,0,0,0,1,0]])
    assert abs(unit["rank_l2"]-1)<1e-13 and abs(unit["rank_entry"][1]-.5)<1e-13
    data = Path(__file__).with_name("res2_s5.txt").read_text().splitlines()[1:]
    rows = [[float(x) for x in line.split()[1:]] for line in data]
    source = "Zenodo 6205431, Tomasz J. Antosiewicz, ReS2 s5 o1 30 deg 600–604 nm"
    result = check(rows,source)
    separate = [check([row],source) for row in rows]
    assert abs(result["rank_entry"][1]-.000766673453)<1e-12
    assert abs(result["rank_l2"]-.002009316503)<1e-12
    assert max(t["rank_entry"][1] for t in separate)<.000600
    u,v = result["direction"]
    assert abs(abs(u)+abs(v)-1)<1e-14
    assert all(max(abs(u*b-v*a),abs(u*e+v*f))<=result["rank_entry"][1]+1e-14
               for a,b,c,d,e,f in rows)
    print("Measured axis test",result)
    print("Independent frames by wavelength",[t["rank_entry"][1] for t in separate])

    from math import hypot
    for limit,target in [(0.,.000812),(1.,.000797931129),(5.,.000766673453)]:
        fit = axis_test(spectra=rows,source=source,axis_limit_deg=limit)
        low,high = fit["diagonal_entry"]
        assert low<=target<=high and high-low<4e-12
        witness = fit["witness"]
        angles = witness["angles_deg"]
        assert max(map(abs,angles))<=limit+1e-10
        for model,row in zip(witness["models"],rows):
            d,f,r = model["diagonal"]
            assert hypot(d,f,r)<=1+1e-12
            M = rotate([[1,d,0,0],[d,1,0,0],[0,0,r,f],[0,0,-f,r]],*angles)
            observed = [M[0][1],M[1][0],M[2][2],M[3][3],M[2][3],M[3][2]]
            assert max(abs(a-b) for a,b in zip(observed,row))<=high
        pure = fit["jones_witness"]
        lower,upper = fit["jones_entry"]
        assert upper-lower<5e-12 and upper>=target
        for model,row in zip(pure["models"],rows):
            a,b = [complex(*v) for v in model["jones_ps"]]
            assert abs(max(abs(a),abs(b))-1)<1e-12
            power = (abs(a)**2+abs(b)**2)/2
            d = (abs(a)**2-abs(b)**2)/(2*power)
            z = a*b.conjugate()/power
            M = rotate([[1,d,0,0],[d,1,0,0],[0,0,z.real,-z.imag],
                        [0,0,z.imag,z.real]],*pure["angles_deg"])
            observed = [M[0][1],M[1][0],M[2][2],M[3][3],M[2][3],M[3][2]]
            assert max(abs(a-b) for a,b in zip(observed,row))<=upper
        print("Jones replay",limit,fit["jones_entry"],pure["angles_deg"])
        print("Common rotated diagonal",limit,[low,high],angles)
    # Rank alone allows this row, but M44 and M33 cannot both be correct.
    conflict = axis_test(spectra=[[0,0,.8,-.8,0,0]],source="synthetic",axis_limit_deg=0)
    assert conflict["diagonal_entry"][0]==0
    assert abs(conflict["witness"]["error"]-.8)<1e-10

    zero = axis_test(spectra=[[0.]*6],source="synthetic mixture",axis_limit_deg=0)
    assert zero["witness"]["error"]<1e-12
    assert abs(zero["jones_witness"]["error"]-1/3**.5)<1e-10
