"""Detached, standard-library reader for trusted OS Photonics tetrahedral sweeps."""
import argparse
import hashlib
import json
import math
from itertools import combinations
from zipfile import ZipFile

SCHEMA = "os-photonics/tetra/1"


class Reader:
    """Use as a context manager. Only requested pages are verified."""

    def __init__(self, filename):
        self.file = ZipFile(filename)
        try:
            self.index = json.loads(self.file.read("manifest.json"))
            if self.index["schema"] != SCHEMA:
                raise ValueError("unsupported tetrahedral archive")
        except BaseException:
            self.file.close()
            raise

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.file.close()

    def summary(self):
        return {k: self.index[k] for k in ("schema", "source", "page_size", "lines")}

    def read(self, key, start=0, stop=None):
        """Read [start,stop) of a named array, or an unsliced JSON object."""
        spec = self.index["members"][key]
        n = spec.get("count", 1)
        if stop is None:
            stop = n
        if type(start) != int or type(stop) != int or not 0 <= start < stop <= n:
            raise ValueError("expected nonempty half-open index range")
        size = self.index["page_size"]
        result = []
        for i in range(start//size, (stop-1)//size + 1):
            name = f"{key}/{i}.json"
            raw = self.file.read(name)
            if hashlib.sha256(raw).hexdigest() != spec["sha256"][i]:
                raise ValueError("changed member " + name)
            page = json.loads(raw)
            if "count" not in spec:
                return page
            if len(page) != min(size, n-i*size):
                raise ValueError("wrong page length")
            result.extend(page[max(0, start-i*size):stop-i*size])
        return result

    def mesh(self):
        mesh = {k: self.read(k) for k in ("vertices_nm", "tetrahedra", "regions")}
        mesh["boundaries"] = {k:self.read(f"faces/{i}")
                              for i,k in enumerate(self.index["groups"])}
        return mesh

    def window(self, line, start, stop):
        """Cell-aligned data with the referenced vertices and oriented edge samples."""
        if type(line) != int or not 0 <= line < len(self.index["lines"]):
            raise ValueError("unknown line")
        info = self.index["lines"][line]
        cells = self.read("tetrahedra", start, stop)

        def gather(key, rows):
            size = self.index["page_size"]
            n = self.index["members"][key]["count"]
            out = {}
            page = None
            for j in sorted(set(j for row in rows for j in row)):
                if page != j//size:
                    page = j//size
                    values = self.read(key, page*size, min(n, (page+1)*size))
                out[j] = values[j%size]
            return out

        edges = self.read("cell_edges", start, stop)
        v = gather("vertices_nm", cells)
        u = gather(f"{line}/edge_V", edges)
        data = {k:self.read(f"{line}/{k}", start, stop) for k in info["cell_keys"]}
        return dict(line=line, start=start, stop=stop, wavelength_nm=info["wavelength_nm"],
                    tetrahedra=cells, regions=self.read("regions", start, stop),
                    xyz_nm=[[v[j] for j in row] for row in cells],
                    local_V=[[u[j] for j in row] for row in edges], **data)


    def probe(self, line, points_nm, *, tolerance=0.):
        """Interpolate inside cells. Keep every one-sided trace at shared faces."""
        if type(line) is not int or not 0 <= line < len(self.index["lines"]):
            raise ValueError("unknown line")
        if not points_nm or any(len(p) != 3 or any(
                type(x) not in (float,int) or not math.isfinite(x) for x in p) for p in points_nm):
            raise ValueError("supply xyz coordinates in nm")
        if type(tolerance) not in (int,float) or not 0 <= tolerance < math.inf:
            raise ValueError("invalid barycentric tolerance")
        size = self.index["page_size"]
        hits = [[] for p in points_nm]
        n = self.index["members"]["tetrahedra"]["count"]
        for j,box in enumerate(self.index["bounds_nm"]):
            # For weights >= -t, a point can overshoot the hull by <= 3*t*span.
            candidates = [i for i,p in enumerate(points_nm) if all(
                lo-3*tolerance*(hi-lo) <= x <= hi+3*tolerance*(hi-lo)
                for x,(lo,hi) in zip(p,box))]
            if not candidates:
                continue
            w = self.window(line,j*size,min(n,(j+1)*size))
            for k,xyz in enumerate(w["xyz_nm"]):
                order = sorted(range(4),key=w["tetrahedra"][k].__getitem__)
                a,b,c,d = [xyz[m] for m in order]
                u,v,r = [_sub(p,a) for p in (b,c,d)]
                det = _dot(u,_cross(v,r))
                grad = [[x/det for x in g] for g in (_cross(v,r),_cross(r,u),_cross(u,v))]
                grad.insert(0,[-sum(cols) for cols in zip(*grad)])
                for i in candidates:
                    bary = [_dot(g,_sub(points_nm[i],a)) for g in grad[1:]]
                    bary.insert(0,1-sum(bary))
                    if min(bary) < -tolerance:
                        continue
                    e = [0j]*3
                    for (s,t),z in zip(combinations(range(4),2),w["local_V"][k]):
                        for axis in range(3):
                            e[axis] += complex(*z)*1e9*(bary[s]*grad[t][axis]-bary[t]*grad[s][axis])
                    h = w["magnetic_A_m"][k]
                    flux = _cross(e,[complex(*z).conjugate() for z in h])
                    hits[i].append(dict(cell=j*size+k,region=w["regions"][k],
                                        field_V_m=[[z.real,z.imag] for z in e],magnetic_A_m=h,
                                        poynting_W_m2=[z.real/2 for z in flux]))
        return [dict(point_nm=p,traces=rows) for p,rows in zip(points_nm,hits)]


def _sub(a,b):
    return [x-y for x,y in zip(a,b)]


def _cross(a, b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def _dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def _apply(tensor, vector):
    if len(tensor) == 2:
        return [complex(*tensor)*x for x in vector]
    return [_dot([complex(*z) for z in row],vector) for row in tensor]


def audit(window):
    """Independent local constitutive work and Whitney edge checks in SI."""
    mu = 4e-7*math.pi
    c = 299792458.
    eps = 1/(mu*c*c)
    omega = math.tau*c/(window["wavelength_nm"]*1e-9)
    losses, sources, errors = [], [], []
    for i, xyz in enumerate(window["xyz_nm"]):
        def vector(k):
            return [complex(*z) for z in window[k][i]]
        e, h = vector("field_V_m"), vector("magnetic_A_m")
        b = _apply(window["mu_r"][i],h) if "mu_r" in window else h
        curl = [1j*omega*mu*x for x in b]
        centre = [sum(axis)/4 for axis in zip(*xyz)]
        p = [[(x-y)*1e-9 for x,y in zip(point,centre)] for point in xyz]
        d = [[x-y for x,y in zip(point,p[0])] for point in p[1:]]
        volume = abs(_dot(d[0],_cross(d[1],d[2])))/6

        # E = E_c + curl(E) cross (r-r_c)/2. Four symmetric degree-two samples.
        def field(r):
            return [x+y/2 for x,y in zip(e,_cross(curl,r))]
        power = 0.
        for point in p:
            f = field([x/math.sqrt(5) for x in point])
            power += eps*_dot([x.conjugate() for x in f],_apply(window["epsilon_r"][i],f)).imag/4
        power += mu*_dot([x.conjugate() for x in h],b).imag
        losses.append(volume*omega*power/2)
        j = vector("current_A_m2") if "current_A_m2" in window else [0]*3
        sources.append(-volume*_dot([x.conjugate() for x in j],e).real/2)
        order = sorted(range(4),key=window["tetrahedra"][i].__getitem__)
        for (a,b_index), voltage in zip(combinations(order,2),vector("local_V")):
            midpoint = [(x+y)/2 for x,y in zip(p[a],p[b_index])]
            tangent = [y-x for x,y in zip(p[a],p[b_index])]
            errors.append(abs(_dot(field(midpoint),tangent)-voltage))
    return dict(absorbed_W=math.fsum(losses), source_W=math.fsum(sources),
                max_edge_error_V=max(errors),
                max_loss_error_W=max(abs(x-y) for x,y in zip(losses,window["absorbed_W"])),
                max_source_error_W=max(abs(x-y) for x,y in zip(sources,window["source_W"])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--cells", nargs=3, type=int, metavar=("LINE","START","STOP"))
    choice.add_argument("--audit", nargs=3, type=int, metavar=("LINE","START","STOP"))
    choice.add_argument("--probe", type=int, metavar="LINE", help="read xyz nm array from stdin")
    parser.add_argument("--tolerance", type=float, default=0.)
    choice.add_argument("--array", nargs=3, metavar=("KEY","START","STOP"))
    args = parser.parse_args()
    with Reader(args.archive) as reader:
        if args.probe is not None:
            import sys
            result = reader.probe(args.probe,json.load(sys.stdin),tolerance=args.tolerance)
        elif args.audit:
            result = audit(reader.window(*args.audit))
        elif args.cells:
            result = reader.window(*args.cells)
        elif args.array:
            key, first, last = args.array
            result = reader.read(key,int(first),int(last))
        else:
            result = reader.summary()
        print(json.dumps(result,allow_nan=False))
