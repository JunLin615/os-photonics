"""Read a rectangular field from a trusted aperture_tiles ZIP without the solver."""
import argparse
import hashlib
import json
import math
import sys
from zipfile import ZipFile


def _check(condition, message):
    if not condition:
        raise ValueError(message)


def _pair(value, lower):
    return (isinstance(value,list) and len(value)==2
            and all(type(x) is int and x>=lower for x in value))


def _sample(value, scalar):
    pair = [value] if scalar else value
    return (isinstance(pair,list) and len(pair)==(1 if scalar else 2)
            and all(type(x) in (int,float) and math.isfinite(x) for x in pair))


def _member(z, name, digest):
    raw = z.read(name)
    _check(hashlib.sha256(raw).hexdigest()==digest, f"digest mismatch for {name}")
    return json.loads(raw)


def _frame(step, first):
    frame = step["frame"]
    origin = [o+first[1]*u*step["dx_nm"]+first[0]*v*step["dy_nm"]
              for o,u,v in zip(frame["origin_nm"],frame["u"],frame["v"])]
    return dict(frame,origin_nm=origin)


def _fields(result, path, first, shape, full):
    step = path["steps"][-1]
    plane = result["plane"]
    _check(result["status"]=="propagated" and result["first"]==first
           and result["shape"]==shape and result["full_shape"]==step["shape"]==full
           and result["full_frame"]==step["frame"] and result["frame"]==_frame(step,first)
           and result["source"]==path["source"], "tile registration mismatch")
    u,v = step["frame"]["u"],step["frame"]["v"]
    normal = [u[i-2]*v[i-1]-u[i-1]*v[i-2] for i in range(3)]
    _check(result["normal"]==normal and all(plane[k]==step[k] for k in ("dx_nm","dy_nm"))
           and plane["wavelength_nm"]==path["plane"]["wavelength_nm"]
           and plane["n"]==path["plane"].get("n",1), "inconsistent field metadata")
    if "field_unit_v_m" not in path["plane"]:
        return {"field":plane["field"]}
    _check(plane["field_unit_v_m"]==1,"unknown electric field scale")
    return dict(ex=plane["ex"],ey=plane["ey"],ez_V_m=result["ez_V_m"],
                **{"h"+k+"_A_m":result["H_A_m"][k] for k in "xyz"},
                flux_z_W_m2=result["flux_z_W_m2"])


def read(filename, first, shape):
    """Read only intersecting tile records. Reject uncovered or multiply covered samples."""
    _check(_pair(first,0) and _pair(shape,1),"expected first and shape as row,column pairs")
    y,x = first
    rows,cols = shape
    fields = {}
    used = []
    digest = None
    filenames = filename if isinstance(filename,(list,tuple)) else [filename]
    for number,part in enumerate(filenames):
        checked = False
        with ZipFile(part) as z:
            manifest = json.loads(z.read("manifest.json"))
            schema = manifest["schema"]
            strips = schema=="os-photonics/field-strips/1"
            _check(strips or schema in ("os-photonics/archive/1","os-photonics/archive/2"),"unknown archive")
            for line,entry in enumerate(manifest["entries"],1):
                if entry.get("utility")!="aperture_tiles" or not entry["ok"]:
                    continue
                summary = {s["path"][0]:s["value"] for s in entry["selected"] if len(s["path"])==1}
                start,size,full = (summary[k] for k in ("first","shape","full_shape"))
                _check(_pair(start,0) and _pair(size,1) and _pair(full,1),"invalid tile sizes")
                j,i = start
                ny,nx = size
                top,left = max(y,j),max(x,i)
                bottom,right = min(y+rows,j+ny),min(x+cols,i+nx)
                if bottom<=top or right<=left:
                    continue
                _check(entry["line"]==line and entry["id"]==f"{j},{i}" and summary["status"]=="propagated"
                       and j+ny<=full[0] and i+nx<=full[1] and y+rows<=full[0] and x+cols<=full[1],
                       "invalid window registration")
                record = _member(z,f"{line}.json",entry["sha256"])
                request = record["input"]
                args = request["arguments"]
                _check(request["utility"]=="aperture_tiles" and args["first"]==start and args["shape"]==size,
                       "tile request mismatch")
                if strips or schema.endswith("/2"):
                    key = entry["path_sha256"]
                    _check(args["path"]=={"sha256":key},"boundary reference mismatch")
                    if not checked:
                        path = _member(z,f"paths/{key}.json",key)
                        if strips:
                            _check(key==manifest["path_sha256"],"job reference mismatch")
                            path = path["path"]
                        checked = True
                else:
                    path = args["path"]
                    key = hashlib.sha256(json.dumps(path,separators=(",",":"),allow_nan=False).encode()).hexdigest()
                _check(digest is None or digest==key,"mixed paths")
                digest = key
                r = record["result"]
                grids = _fields(r,path,start,size,full)
                if not fields:
                    fields = {k:[[None]*cols for _ in range(rows)] for k in grids}
                for name,grid in grids.items():
                    _check(len(grid)==ny and all(len(row)==nx for row in grid),"invalid tile grid")
                    for a in range(top,bottom):
                        dest = fields[name][a-y]
                        _check(all(v is None for v in dest[left-x:right-x]),"overlapping tiles")
                        values = grid[a-j][left-i:right-i]
                        _check(all(_sample(v,name=="flux_z_W_m2") for v in values),"invalid field data")
                        dest[left-x:right-x] = values
                used.append(dict(id=entry["id"],sha256=entry["sha256"]))
                if len(filenames)>1:
                    used[-1]["archive_index"] = number
                normal = r["normal"]
                del record, request, args, r, grids, grid
    _check(fields and all(v is not None for grid in fields.values() for row in grid for v in row),
           "incomplete window")
    step = path["steps"][-1]
    return dict(source=path["source"], first=first, shape=shape, full_shape=step["shape"],
                frame=_frame(step,first), full_frame=step["frame"], normal=normal,
                dx_nm=step["dx_nm"],dy_nm=step["dy_nm"],wavelength_nm=path["plane"]["wavelength_nm"],
                n=path["plane"].get("n",1),phase="exp(-iwt)",path_sha256=digest,tiles=used,fields=fields)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",nargs="+")
    parser.add_argument("--first",type=int,nargs=2,required=True)
    parser.add_argument("--shape",type=int,nargs=2,required=True)
    args = parser.parse_args()
    try:
        print(json.dumps(read(args.archive,args.first,args.shape),allow_nan=False))
    except (ValueError,KeyError) as exc:
        sys.exit(str(exc))
