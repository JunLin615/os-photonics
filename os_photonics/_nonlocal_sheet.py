"""Sparse linear scattering between distinct finite sheet samples."""
from .finite_aperture import _pair, _number


def prepare(screen, plane):
    spec = screen["coupling"]
    shape = screen["shape"]
    if (not isinstance(shape,list) or len(shape)!=2 or
            any(type(n) is not int or n<=0 for n in shape)):
        raise ValueError("coupling needs a positive grid shape")
    if (not isinstance(spec,dict) or set(spec) != {"source","kind","wavelength_nm","n","blocks"}
            or not isinstance(spec["source"],str) or not spec["source"].strip()
            or spec["kind"] not in ("synthetic","computed","measured","fitted")
            or not _number(spec["wavelength_nm"]) or spec["wavelength_nm"] != plane["wavelength_nm"]
            or not _number(spec["n"]) or spec["n"] != plane.get("n",1)):
        raise ValueError("declare coupling origin, kind and matching wavelength_nm, n")
    names = ("t_front","r_back","r_front","t_back")
    if not isinstance(spec["blocks"],dict) or set(spec["blocks"]) != set(names):
        raise ValueError("supply all four coupling blocks")

    def address(p):
        if (not isinstance(p,list) or len(p)!=2 or
                any(type(i) is not int or not 0<=i<n for i,n in zip(p,shape))):
            raise ValueError("coupling address must be a screen [row,column]")
        return tuple(p)

    def block(links):
        if not isinstance(links,list):
            raise ValueError("each coupling block is a list of links")
        paths = {}
        for link in links:
            if not isinstance(link,dict) or set(link)!={"input","output","matrix"}:
                raise ValueError("supply input, output and complex Jones matrix")
            key = (address(link["input"]),address(link["output"]))
            matrix = link["matrix"]
            if (key in paths or not isinstance(matrix,list) or len(matrix)!=2
                    or any(not isinstance(row,list) or len(row)!=2 or not all(map(_pair,row))
                           for row in matrix)):
                raise ValueError("supply a unique 2x2 complex map per address pair")
            paths[key] = [complex(*z) for row in matrix for z in row]

        def apply(field):
            rows,cols = shape
            x,y = ([[0j]*cols for _ in range(rows)] for _ in range(2))
            for ((j,i),(v,u)),(a,b,c,d) in paths.items():
                ex = complex(*field["ex"][j][i])
                ey = complex(*field["ey"][j][i])
                x[v][u] += a*ex+b*ey
                y[v][u] += c*ex+d*ey

            def pairs(grid):
                return [[[z.real,z.imag] for z in row] for row in grid]
            return dict(field,ex=pairs(x),ey=pairs(y))
        return apply

    return tuple(block(spec["blocks"][k]) for k in names)
