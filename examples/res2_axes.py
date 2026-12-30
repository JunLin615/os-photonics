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
