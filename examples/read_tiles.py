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


def _entries(z,manifest,first,shape,seek):
    if manifest["schema"]!="os-photonics/field-strips/2":
        yield from enumerate(manifest["entries"],1)
        return
    if seek:
        key = manifest["path_sha256"]
        job = _member(z,f"paths/{key}.json",key)
        height,width = job["path"]["steps"][-1]["shape"]
        dy,dx = job["tile_shape"]
        stride = (width+dx-1)//dx
        total = stride*((height+dy-1)//dy)
        y,x = first
        top,left = y//dy,x//dx
        bottom,right = (y+shape[0]-1)//dy,(x+shape[1]-1)//dx
        _check(y+shape[0]<=height and x+shape[1]<=width,"invalid window registration")
    start = 0
    for number,page in enumerate(manifest["pages"]):
        count = page["count"]
        _check(type(count) is int and count>0,"invalid page count")
        stop = start+count
        if seek:
            # First requested tile at or beyond this row-major page offset.
            row,col = divmod(start,stride)
            candidate = max(top,row+int(col>right))
            if candidate>bottom or candidate*stride+left>=stop:
                start = stop
                continue
        raw = z.read(f"index/{number}.json")
        if hashlib.sha256(raw).hexdigest()!=page["sha256"]:
            raise ValueError("index digest mismatch")
        entries = json.loads(raw)
        if not isinstance(entries,list) or len(entries)!=page["count"] or not entries:
            raise ValueError("invalid index page")
        yield from enumerate(entries,start+1)
        start = stop
    if seek:
        _check(start==total,"invalid index extent")


def _read(filename, first, shape, stream, canonical, seek):
    """Read only intersecting tile records. Reject uncovered or multiply covered samples."""
    _check(_pair(first,0) and _pair(shape,1),"expected first and shape as row,column pairs")
    y,x = first
    rows,cols = shape
    fields = {}
    used = []
    digest = None
    # Exact second differences of the coverage count. Zero everywhere
    # iff the tile multiplicities add to the requested rectangle.
    corners = {}
    def mark(top,left,bottom,right,sign):
        for a,v in ((top,sign),(bottom,-sign)):
            for b,w in ((left,v),(right,-v)):
                corners[a,b] = corners.get((a,b),0)+w
                if not corners[a,b]:
                    del corners[a,b]
    mark(y,x,y+rows,x+cols,-1)
    filenames = filename if isinstance(filename,(list,tuple)) else [filename]
    for number,part in enumerate(filenames):
        checked_key = None
        with ZipFile(part) as z:
            manifest = json.loads(z.read("manifest.json"))
            schema = manifest["schema"]
            strips = schema in ("os-photonics/field-strips/1","os-photonics/field-strips/2")
            _check(strips or schema in ("os-photonics/archive/1","os-photonics/archive/2"),"unknown archive")
            for line,entry in _entries(z,manifest,first,shape,seek):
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
                    if key!=checked_key:
                        path = _member(z,f"paths/{key}.json",key)
                        if canonical:
                            normalized = _canonical(path)
                        if strips:
                            _check(key==manifest["path_sha256"],"job reference mismatch")
                            path = path["path"]
                        checked_key = key
                else:
                    path = args["path"]
                    key = hashlib.sha256(json.dumps(path,separators=(",",":"),allow_nan=False).encode()).hexdigest()
                    if canonical:
                        normalized = _canonical(path)
                identity = normalized if canonical else key
                _check(digest is None or digest==identity,"mixed paths")
                digest = identity
                r = record["result"]
                grids = _fields(r,path,start,size,full)
                if stream:
                    mark(top,left,bottom,right,1)
                    fields = {}
                    used = []
                    y0,x0 = top,left
                    nr,nc = bottom-top,right-left
                else:
                    y0,x0,nr,nc = y,x,rows,cols
                if not fields:
                    fields = {k:[[None]*nc for _ in range(nr)] for k in grids}
                for name,grid in grids.items():
                    _check(len(grid)==ny and all(len(row)==nx for row in grid),"invalid tile grid")
                    for a in range(top,bottom):
                        dest = fields[name][a-y0]
                        _check(all(v is None for v in dest[left-x0:right-x0]),"overlapping tiles")
                        values = grid[a-j][left-i:right-i]
                        _check(all(_sample(v,name=="flux_z_W_m2") for v in values),"invalid field data")
                        dest[left-x0:right-x0] = values
                used.append(dict(id=entry["id"],sha256=entry["sha256"]))
                if len(filenames)>1:
                    used[-1]["archive_index"] = number
                if canonical:
                    used[-1]["path_sha256"] = key
                normal = r["normal"]
                if stream:
                    yield _window(path,[top,left],[nr,nc],normal,digest,used,fields,canonical)
                del record, request, args, r, grids, grid
    if stream:
        _check(not corners,"incomplete window or overlapping tiles")
        return
    _check(fields and all(v is not None for grid in fields.values() for row in grid for v in row),
           "incomplete window")
    yield _window(path,first,shape,normal,digest,used,fields,canonical)


def _canonical(job):
    raw = json.dumps(job,sort_keys=True,separators=(",",":"),allow_nan=False)
    return hashlib.sha256(raw.encode()).hexdigest()


def read(filename,first,shape,canonical=False,seek=False):
    return next(_read(filename,first,shape,False,canonical,seek))


def stream(filename,first,shape,canonical=False,seek=False):
    """Consume to exhaustion before accepting complete coverage."""
    yield from _read(filename,first,shape,True,canonical,seek)


def _window(path,first,shape,normal,digest,used,fields,canonical):
    step = path["steps"][-1]
    return dict(source=path["source"], first=first, shape=shape, full_shape=step["shape"],
                frame=_frame(step,first), full_frame=step["frame"], normal=normal,
                dx_nm=step["dx_nm"],dy_nm=step["dy_nm"],wavelength_nm=path["plane"]["wavelength_nm"],
                n=path["plane"].get("n",1),phase="exp(-iwt)",tiles=used,fields=fields,
                **{"canonical_sha256" if canonical else "path_sha256":digest})


def detect(filename,first,shape,channels,canonical=False,seek=False):
    """Integrate signed normal flux with rectangular, piecewise constant receivers."""
    from fractions import Fraction
    _check(_pair(first,0) and _pair(shape,1) and isinstance(channels,list) and channels,
           "give window and nonempty channel list")
    totals = {}
    for c in channels:
        _check(isinstance(c,dict) and set(c)=={"id","rows","columns","A_W"}
               and isinstance(c["id"],str) and c["id"].strip() and c["id"] not in totals
               and _sample(c["A_W"],True) and c["A_W"]>=0,"invalid receiver")
        for bounds,start,n in zip((c["rows"],c["columns"]),first,shape):
            _check(_sample(bounds,False) and start<=bounds[0]<bounds[1]<=start+n,
                   "receiver outside window")
        totals[c["id"]] = Fraction()
    count = 0
    digest = "canonical_sha256" if canonical else "path_sha256"
    for tile in stream(filename,first,shape,canonical,seek):
        _check("flux_z_W_m2" in tile["fields"],"receiver requires vector flux")
        count += 1
        y,x = tile["first"]
        ny,nx = tile["shape"]
        area = tile["dx_nm"]*tile["dy_nm"]*1e-18
        for c in channels:
            top,bottom = c["rows"]
            left,right = c["columns"]
            for j in range(max(y,math.floor(top)),min(y+ny,math.ceil(bottom))):
                row = tile["fields"]["flux_z_W_m2"][j-y]
                height = min(j+1,bottom)-max(j,top)
                for i in range(max(x,math.floor(left)),min(x+nx,math.ceil(right))):
                    width = min(i+1,right)-max(i,left)
                    # Sum rounded binary products exactly, independent of tile ordering.
                    totals[c["id"]] += Fraction(row[i-x]*area*height*width)
    readings = [dict(c,power_W=float(totals[c["id"]]),
                     current_A=float(totals[c["id"]]*Fraction(c["A_W"]))) for c in channels]
    return dict(status="complete",windows=count,first=first,shape=shape,channels=readings,
                **{k:tile[k] for k in (digest,"source","wavelength_nm","n","normal","full_frame",
                                       "full_shape","dx_nm","dy_nm")})


def _pixel_tiles(z,manifest,job,pixel):
    path = job["path"]
    step = path["steps"][-1]
    detector = step["detector"]
    rows,cols = detector["shape"]
    j,i = pixel
    _check(0<=j<rows and 0<=i<cols,"pixel outside detector")
    m = detector["samples_per_axis"]*(2 if job["fine"] else 1)
    px,py = detector["pitch_nm"]
    ax,ay = detector.get("active_nm",[px,py])
    dx,dy = ax/m,ay/m
    cx,cy = detector["center_nm"]
    x = cx+(i-(cols-1)/2)*px-(m-1)*dx/2
    y = cy+(j-(rows-1)/2)*py-(m-1)*dy/2
    frame = step["frame"]
    origin = [o+x*u+y*v for o,u,v in zip(frame["origin_nm"],frame["u"],frame["v"])]
    grid = dict(frame=dict(frame,origin_nm=origin),shape=[m,m],dx_nm=dx,dy_nm=dy)
    local = dict(path,steps=[grid])
    height,width = job["tile_shape"]
    for a in range(0,m,height):
        for b in range(0,m,width):
            name = f"pixels/{j},{i}/{a},{b}.json"
            key = manifest["tiles"][name]
            result = _member(z,name,key)
            shape = [min(height,m-a),min(width,m-b)]
            fields = _fields(result,local,[a,b],shape,[m,m])
            for field,samples in fields.items():
                _check(len(samples)==shape[0] and all(len(row)==shape[1] and
                       all(_sample(v,field=="flux_z_W_m2") for v in row) for row in samples),
                       "invalid pixel samples")
            yield _window(local,[a,b],shape,result["normal"],manifest["job_sha256"],
                          [dict(id=name,sha256=key)],fields,False)


def pixels(filename,selection=None,A_W=None):
    """Integrate archived active rectangles. An explicit subset skips other tiles."""
    from fractions import Fraction
    with ZipFile(filename) as z:
        manifest = json.loads(z.read("manifest.json"))
        _check(manifest["schema"]=="os-photonics/pixels/1","expected sparse detector")
        job = _member(z,"job.json",manifest["job_sha256"])
        _check(_pair(job["tile_shape"],1),"invalid tile shape")
        available = set(map(tuple,job["pixels"]))
        if selection is None:
            selection = job["pixels"]
        if A_W is None:
            A_W = job["A_W"]
        _check(_sample(A_W,True) and A_W>=0,"invalid responsivity")
        _check(selection and all(_pair(p,0) and tuple(p) in available for p in selection)
               and len(selection)==len(set(map(tuple,selection))),"missing or repeated pixel")
        channels = []
        count = 0
        for pixel in selection:
            power = Fraction()
            for tile in _pixel_tiles(z,manifest,job,pixel):
                count += 1
                area = tile["dx_nm"]*tile["dy_nm"]*1e-18
                power += sum(Fraction(v*area) for row in tile["fields"]["flux_z_W_m2"] for v in row)
            channels.append(dict(id=f"{pixel[0]},{pixel[1]}",pixel=pixel,power_W=float(power),
                                 current_A=float(power*Fraction(A_W)),A_W=A_W,
                                 frame=tile["full_frame"]))
        return dict(status="complete",windows=count,channels=channels,fine=job["fine"],
                    job_sha256=manifest["job_sha256"],detector=job["path"]["steps"][-1]["detector"],
                    **{k:tile[k] for k in ("source","wavelength_nm","n","normal","full_shape","dx_nm","dy_nm")})


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",nargs="+")
    parser.add_argument("--first",type=int,nargs=2)
    parser.add_argument("--shape",type=int,nargs=2)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--stream",action="store_true")
    mode.add_argument("--detect",type=argparse.FileType("r",encoding="utf8"))
    mode.add_argument("--pixels",action="store_true",help="integrate sparse active pixels")
    parser.add_argument("--pixel",action="append",nargs=2,type=int,help="select row column, repeatable")
    parser.add_argument("--responsivity",type=float,help="override sparse detector A/W")
    parser.add_argument("--canonical",action="store_true")
    parser.add_argument("--seek",action="store_true",help="skip disjoint field-strips/2 index pages")
    args = parser.parse_args()
    try:
        if args.pixels:
            if len(args.archive)!=1 or args.first or args.shape or args.canonical or args.seek:
                parser.error("--pixels requires a single archive without window flags")
            print(json.dumps(pixels(args.archive[0],args.pixel,args.responsivity),allow_nan=False))
        elif args.pixel or args.responsivity is not None or not args.first or not args.shape:
            parser.error("supply --first and --shape or use --pixels")
        elif args.detect:
            with args.detect as fp:
                channels = json.load(fp)
            print(json.dumps(detect(args.archive,args.first,args.shape,channels,args.canonical,args.seek),allow_nan=False))
        elif args.stream:
            count = 0
            for tile in stream(args.archive,args.first,args.shape,args.canonical,args.seek):
                print(json.dumps(tile,allow_nan=False))
                count += 1
            print(json.dumps(dict(status="complete",windows=count)))
        else:
            print(json.dumps(read(args.archive,args.first,args.shape,args.canonical,args.seek),allow_nan=False))
    except (ValueError,KeyError) as exc:
        sys.exit(str(exc))
