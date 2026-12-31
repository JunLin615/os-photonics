"""Solve a JSONL sweep on one mesh, with independent page and frequency access."""
import argparse
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import sys
from zipfile import ZipFile, ZIP_DEFLATED

from . import tetra_mesh, tetra_wave, study
from .tetra_reader import Reader, SCHEMA

_INPUT = ("epsilon_r", "mu_r", "current_A_m2")
_OUTPUT = ("field_V_m", "magnetic_A_m", "absorbed_W", "source_W", "electric_W",
           "magnetic_W", "physical_W", "absorber_W")


def _indices(cells, edges):
    lookup = {tuple(edge):i for i, edge in enumerate(edges)}
    return [[lookup[pair] for pair in combinations(sorted(cell),2)] for cell in cells]


def write(filename, *, mesh, lines, source, page_size=512):
    """Stream tetra_wave.solve arguments. New archives only, one solve at a time."""
    if type(page_size) != int or page_size < 1 or not isinstance(source,str) or not source.strip():
        raise ValueError("require positive page size and source note")
    mesh = tetra_mesh.validate(mesh)
    index = dict(schema=SCHEMA, source=source, page_size=page_size, members={},
                 lines=[], groups=list(mesh["boundaries"]))
    with ZipFile(filename,"x",compression=ZIP_DEFLATED) as z:
        def save(key, value, array=False):
            spec = index["members"][key] = dict(sha256=[])
            if array:
                spec["count"] = len(value)
                pages = (value[i:i+page_size] for i in range(0,len(value),page_size))
            else:
                pages = [value]
            for j, page in enumerate(pages):
                raw = json.dumps(page,allow_nan=False,separators=(",",":")).encode()
                spec["sha256"].append(hashlib.sha256(raw).hexdigest())
                z.writestr(f"{key}/{j}.json",raw)

        save("engine",study.engine())
        for key in ("vertices_nm","tetrahedra","regions"):
            save(key,mesh[key],True)
        for j, faces in enumerate(mesh["boundaries"].values()):
            save(f"faces/{j}",faces,True)
        index["bounds_nm"] = []
        cells = mesh["tetrahedra"]
        for start in range(0,len(cells),page_size):
            xyz = [mesh["vertices_nm"][i] for cell in cells[start:start+page_size] for i in cell]
            index["bounds_nm"].append([[min(x),max(x)] for x in zip(*xyz)])
        seen = set()
        for i, line in enumerate(lines):
            args = json.loads(json.dumps(line,allow_nan=False))
            for key in _INPUT:
                table = args.get(key)
                if isinstance(table,dict):
                    if set(table) != set(mesh["regions"]):
                        raise ValueError("supply exactly one value per physical region")
                    args[key] = [table[name] for name in mesh["regions"]]
            if args["wavelength_nm"] in seen:
                raise ValueError("combine coherent drives before writing a wavelength")
            seen.add(args["wavelength_nm"])
            wave = tetra_wave.solve(mesh=mesh,**args)
            edges = wave.pop("edges")
            if not i:
                save("edges",edges,True)
                save("cell_edges",_indices(mesh["tetrahedra"],edges),True)
            save(f"{i}/edge_V",wave.pop("edge_V"),True)
            keys = []
            for data, fields in ((args,_INPUT),(wave,_OUTPUT)):
                for key in fields:
                    if data.get(key) is not None:
                        save(f"{i}/{key}",data.pop(key),True)
                        keys.append(key)
            save(f"{i}/settings",args)
            index["lines"].append(dict(wave,cell_keys=keys))
            del wave, args, edges
        if not seen:
            raise ValueError("provide at least one line")
        z.writestr("manifest.json",json.dumps(index,allow_nan=False))
    return {k:index[k] for k in ("schema","source","page_size","lines")}


def replay(filename, line):
    """Re-solve one whole frequency. Compare exact fields separately from environment."""
    with Reader(filename) as r:
        if type(line) != int or not 0 <= line < len(r.index["lines"]):
            raise ValueError("unknown line")
        summary = dict(r.index["lines"][line])
        keys = summary.pop("cell_keys")
        mesh = tetra_mesh.validate(r.mesh())
        args = r.read(f"{line}/settings")
        for key in keys:
            if key in _INPUT:
                args[key] = r.read(f"{line}/{key}")
        wave = tetra_wave.solve(mesh=mesh,**args)
        diff = []
        edges = wave.pop("edges")
        if edges != r.read("edges"):
            diff.append("edges")
        if _indices(mesh["tetrahedra"],edges) != r.read("cell_edges"):
            diff.append("cell_edges")
        for key in ["edge_V"]+[k for k in keys if k in _OUTPUT]:
            if wave.pop(key) != r.read(f"{line}/{key}"):
                diff.append(key)
        if wave != summary:
            diff.append("summary")
        return dict(line=line,matches=not diff,changed=diff,same_engine=study.engine()==r.read("engine"))


def heat(filename, *, weights):
    """Recover cell W for the heat solver. Give a power multiplier for every line."""
    with Reader(filename) as r:
        if len(weights) != len(r.index["lines"]) or any(
                type(x) not in (int,float) or not 0 <= x < math.inf for x in weights):
            raise ValueError("require finite nonnegative power weights for all lines")
        n = r.index["members"]["regions"]["count"]
        total = [0.]*n
        for i,w in enumerate(weights):
            if w:
                for j,p in enumerate(r.read(f"{i}/physical_W")):
                    total[j] += w*p
        if not all(math.isfinite(x) for x in total):
            raise ValueError("nonfinite weighted power")
        return dict(mesh=r.mesh(),absorbed_W=total)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="task",required=True)
    run = sub.add_parser("write")
    run.add_argument("archive")
    run.add_argument("mesh",type=Path)
    run.add_argument("--scale-nm",type=float,help="read ASCII Gmsh instead of JSON")
    run.add_argument("--source",required=True)
    run.add_argument("--page-size",type=int,default=512)
    check = sub.add_parser("replay")
    check.add_argument("archive")
    check.add_argument("line",type=int)
    args = parser.parse_args()
    if args.task == "write":
        text = args.mesh.read_text(encoding="utf8")
        mesh = json.loads(text) if args.scale_nm is None else tetra_mesh.load(text=text,scale_nm=args.scale_nm)
        result = write(args.archive,mesh=mesh,lines=map(json.loads,sys.stdin),
                       page_size=args.page_size,source=args.source)
    else:
        result = replay(args.archive,args.line)
    print(json.dumps(result,allow_nan=False))
    return 0 if result.get("matches",True) else 1


if __name__ == "__main__":
    sys.exit(main())
