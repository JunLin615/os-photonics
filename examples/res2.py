"""Measured ReS2 sample 5, o1. Credit and limits in docs/res2.md."""
from math import hypot, isfinite, sqrt

HEADER = b"nm M12 M21 M33 M44 M34 M43"


def select(data,angle=30):
    import hashlib
    if hashlib.sha256(data).hexdigest()!="d0829e8971b75d19952972b26315212ac9cdc7e72f3c714fc62c3567059648c4":
        raise ValueError("unexpected sample or revision")
    lines = data.splitlines()
    labels = lines[1].decode().split("\t")
    if angle not in (30,45):
        raise ValueError("only the recorded training and held incidence")
    indices = [labels.index(f"{name} ({angle:.2f}°)") for name in HEADER.decode().split()[1:]]
    if not all(k%2==1 for k in indices):
        raise ValueError("expected measured columns")
    rows = [HEADER]
    for line in lines[2:]:
        cells = line.split(b"\t")
        if 600<=float(cells[0])<=604:
            rows.append(b" ".join([cells[0],*(cells[k] for k in indices)]))
    return b"\n".join(rows)+b"\n"


def consistency(a,b,c,d,e,f):
    """Necessary physicality test for six M11-normalized elements."""
    co = hypot(a+b,c+d,e-f)/2
    cross = hypot(a-b,c-d,e+f)/2
    excess = max(0.,co+cross-1)
    return co,cross,excess,excess/sqrt(6)


def replay(data):
    header,*rows = data.splitlines()
    if header!=HEADER or len(rows)!=5:
        raise ValueError("expected five measured rows")
    for nm,row in enumerate(rows,600):
        w,a,b,c,d,e,f = map(float,row.split())
        if w!=nm or not all(isfinite(x) for x in (a,b,c,d,e,f)):
            raise ValueError("unexpected wavelength or invalid reading")
        yield w,a-b,c-d,e+f,*consistency(a,b,c,d,e,f)


def extract(path,angle=30):
    import hashlib
    from zipfile import ZipFile
    raw = path.read_bytes()
    if hashlib.md5(raw).hexdigest()!="d42f136733be2c9ce7be5924b893904f":
        raise ValueError("expected the original Zenodo 6205431 archive")
    from io import BytesIO
    with ZipFile(BytesIO(raw)) as archive:
        data = archive.read("zenodo-dataset/ReS2/ReS2-data/1-s5-o1-mm.txt")
    return select(data,angle)


if __name__ == "__main__":
    from pathlib import Path
    import sys
    fixture = Path(__file__).with_name("res2_s5.txt")
    if len(sys.argv)>1:
        if extract(Path(sys.argv[1]))!=fixture.read_bytes():
            raise ValueError("published extract differs")
    print("nm M12-M21 M33-M44 M34+M43 co cross excess min_max_correction")
    for row in replay(fixture.read_bytes()):
        print("%.0f %+.6f %+.6f %+.6f %.9f %.9f %.9f %.9f" % row)
    print("cross-block norm unavailable from six elements")
