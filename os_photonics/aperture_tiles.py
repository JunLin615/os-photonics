"""Independent final observation windows, with full input for archive replay."""
import json
import sys
from contextlib import contextmanager
from tempfile import TemporaryFile

from .finite_aperture import _sources, _pair as _complex_pair
from .aperture_path import _screen

from . import archive
from .aperture_path import _path


def _pair(values, lower):
    return (isinstance(values,list) and len(values)==2
            and all(type(v) is int and v >= lower for v in values))


def _pixel_spec(path,pixels,A_W,fine):
    """Resolve selected active rectangles on a common, tilted observation lattice."""
    from .finite_aperture import _detector_grid, _number
    step = path["steps"][-1]
    (rows,cols),center,pitch,active,count = _detector_grid(step["detector"])
    if (type(fine) is not bool or not _number(A_W) or A_W<0 or not isinstance(pixels,list)
            or not pixels or any(not _pair(p,0) or p[0]>=rows or p[1]>=cols for p in pixels)
            or len(set(map(tuple,pixels)))!=len(pixels)):
        raise ValueError("supply distinct detector pixels and nonnegative responsivity")
    return rows,cols,center,pitch,active,2*count if fine else count


def detector_windows(path, *, pixels, A_W, fine=True):
    """Yield one active grid per selected pixel for arbitrary pitch ratios."""
    rows,cols,center,pitch,active,m = _pixel_spec(path,pixels,A_W,fine)
    prepared = boundary(path)
    step = prepared["steps"][-1]
    for j,i in pixels:
        local = [center[0]+(i-(cols-1)/2)*pitch[0],center[1]+(j-(rows-1)/2)*pitch[1]]
        spec = dict(step["detector"],shape=[1,1],center_nm=local)
        job = detector_grid(dict(prepared,steps=[dict(step,detector=spec)]),
                            pixels=[[0,0]],A_W=A_W,fine=fine)
        job["channels"][0]["id"] = f"{j},{i}"
        yield dict(job,pixel=[j,i],center_nm=local)


def detector_grid(path, *, pixels, A_W, fine=True):
    """Resolve selected active rectangles on a common, tilted observation lattice."""
    from math import isclose
    step = path["steps"][-1]
    rows,cols,center,pitch,active,m = _pixel_spec(path,pixels,A_W,fine)

    def axis(k,n):
        spacing = active[k]/m
        stride = round(pitch[k]/spacing) if n>1 else m
        if n>1 and not isclose(stride*spacing,pitch[k],rel_tol=1e-13):
            raise ValueError("pixel pitch must span whole subcells, or use detector_windows")
        offset = center[k]-((n-1)*pitch[k]+(m-1)*spacing)/2
        return spacing,stride,offset,(n-1)*stride+m

    dx,sx,x,nx = axis(0,cols)
    dy,sy,y,ny = axis(1,rows)
    frame = step["frame"]
    origin = [o+x*u+y*v for o,u,v in zip(frame["origin_nm"],frame["u"],frame["v"])]
    grid = dict(step,frame=dict(frame,origin_nm=origin),dx_nm=dx,dy_nm=dy,shape=[ny,nx])
    del grid["detector"]
    contacts = [dict(id=f"{j},{i}",rows=[j*sy,j*sy+m],columns=[i*sx,i*sx+m],A_W=A_W)
                for j,i in pixels]
    return dict(path=dict(path,steps=[*path["steps"][:-1],grid]),channels=contacts,
                samples_per_axis=m,shape=[ny,nx])


def solve(*, path, first, shape, strip_columns=None):
    if strip_columns is None:
        return _tile(path,first,shape,None)
    with _spool(path,strip_columns) as (last,emitters):
        return _tile(last,first,shape,emitters)


def _tile(path,first,shape,emitters):
    full = path["steps"][-1]["shape"]
    if (set(path) != {"source","plane","frame","steps"} or not _pair(first,0)
            or not _pair(shape,1) or not _pair(full,1)
            or any(i+n>m for i,n,m in zip(first,shape,full))):
        raise ValueError("require a nonempty final-plane window inside the target")
    result = _path(**path,window=(first,shape),emitters=emitters)["steps"][-1]
    frame = result["frame"]
    result["frame"] = dict(frame,origin_nm=[
        o+first[1]*u*result["plane"]["dx_nm"]+first[0]*v*result["plane"]["dy_nm"]
        for o,u,v in zip(frame["origin_nm"],frame["u"],frame["v"])])
    result.pop("screened_input",None)
    result.update(first=first,shape=shape,full_shape=full,full_frame=frame)
    return result


def _windows(path, tile_shape):
    full = path["steps"][-1]["shape"]
    if not _pair(tile_shape,1) or not _pair(full,1):
        raise ValueError("require positive [rows,columns] sizes")
    ny,nx = tile_shape
    for j in range(0,full[0],ny):
        for i in range(0,full[1],nx):
            yield dict(path=path,first=[j,i],shape=[min(ny,full[0]-j),min(nx,full[1]-i)])


def boundary(path):
    """Prepare the last unscreened input plane with the original finite-stop checks."""
    if set(path) != {"source","plane","frame","steps"}:
        raise ValueError("expected a path with source, plane, frame and steps")
    prefix = _path(**path,stop_before_last=True)["steps"]
    if not prefix:
        return path
    return dict(source=path["source"],frame=prefix[-1]["frame"],plane=prefix[-1]["plane"],
                steps=path["steps"][-1:])


def stream(*, path, tile_shape, strip_columns=None):
    """Compute intermediate stops once and yield final tiles in row-major order."""
    if strip_columns is not None:
        with _spool(path,strip_columns) as (last,emitters):
            for args in _windows(last,tile_shape):
                yield _tile(**args,emitters=emitters)
        return
    for args in _windows(boundary(path),tile_shape):
        yield solve(**args)


def write(filename, *, path, tile_shape, project=None, reuse=False, share_paths=False, strip_columns=None, tile_rows=None):
    """Use one archive case per window. A failed tile does not suppress later tiles."""
    if type(reuse) is not bool:
        raise ValueError("reuse must be boolean")
    if reuse and strip_columns is not None:
        raise ValueError("use strip_columns without full boundary reuse")
    prepared = boundary(path) if reuse else path
    windows = _windows(prepared,tile_shape)
    if tile_rows is not None:
        if (not _pair(tile_rows,0) or not _pair(tile_shape,1)
                or not 0<=tile_rows[0]<tile_rows[1]<=(path["steps"][-1]["shape"][0]+tile_shape[0]-1)//tile_shape[0]):
            raise ValueError("supply a nonempty half-open range of tile row indices")
        windows = (w for w in windows if tile_rows[0]<=w["first"][0]//tile_shape[0]<tile_rows[1])
    first = next(windows)

    def rows():
        from itertools import chain
        if reuse and len(path["steps"]) > 1:
            yield dict(id="upstream",request=dict(utility="aperture_path",
                       arguments=dict(path,steps=path["steps"][:-1])),paths=[["status"]])
        for args in chain([first],windows):
            if strip_columns is not None:
                args["strip_columns"] = strip_columns
            j,i = args["first"]
            yield dict(id=f"{j},{i}",request=dict(utility="aperture_tiles",arguments=args),
                       paths=[["first"],["shape"],["full_shape"],["status"]])
    return archive.write(filename,rows(),source=path["source"],project=project,share_paths=share_paths)



class _Strips:
    """Replay screened tangential tiles in the exact original summation order."""
    def __init__(self,subcells):
        self.file = TemporaryFile(mode="w+t",encoding="utf8")
        self.subcells = subcells
        self.count = 0

    def append(self,first,plane):
        self.count += sum(1 for _ in _sources(plane,self.subcells,[0,0],first))
        self.file.write(json.dumps([first,plane],allow_nan=False)+"\n")

    def __len__(self):
        return self.count

    def __iter__(self):
        self.file.seek(0)
        for line in self.file:
            first,plane = json.loads(line)
            yield from _sources(plane,self.subcells,[0,0],first)


def external(*, path, tile_shape, strip_columns, source_shape, illumination, screens=None, include=None, _cache=None):
    """Propagate row-major JSONL strips supplied by caller-owned iterables."""
    if not _pair(source_shape,1) or not path["steps"]:
        raise ValueError("supply a source shape and at least one gap")
    if set(path["plane"]) & {"field","ex","ey"}:
        raise ValueError("supply plane metadata only")
    feeds = {} if screens is None else screens
    if any(type(i) is not int or not 0<=i<len(path["steps"]) for i in feeds):
        raise ValueError("screen keys are zero-based gap indices")
    streams = {i:iter(lines) for i,lines in feeds.items()}
    with _spool(path,strip_columns,(source_shape,iter(illumination),streams),_cache) as (last,emitters):
        for args in _windows(last,tile_shape):
            if include is None or include(tuple(args["first"])):
                yield _tile(**args,emitters=emitters)


def _read(lines,first,width,names):
    line = next(lines,None)
    if line is None:
        raise ValueError("missing strip")
    row = json.loads(line)
    if not isinstance(row,dict) or row.pop("first",None)!=first or set(row) not in names:
        raise ValueError("unexpected strip registration or components")
    if any(not isinstance(a,list) or len(a)!=width for a in row.values()):
        raise ValueError("wrong strip width")
    return {k:[a] for k,a in row.items()}


def _end(lines):
    if lines is not None and next(lines,None) is not None:
        raise ValueError("extra strip")


def _screens(step,full,feed):
    screens = {k:step[k] for k in ("mask","jones") if k in step}
    if screens and feed is not None:
        raise ValueError("supply inline or external screen once")
    for grid in screens.values():
        if len(grid)!=full[0] or any(len(row)!=full[1] for row in grid):
            raise ValueError("screen must match emitting grid")
    kind = None

    def read(j,i,width):
        nonlocal kind
        if feed is None:
            return {k:[grid[j][i:i+width]] for k,grid in screens.items()}
        row = _read(feed,[j,i],width,[{"mask"},{"jones"}] if kind is None else [kind])
        kind = set(row)
        return row
    return {k:v for k,v in step.items() if k not in screens},read


@contextmanager
def _spool(path,columns,external_data=None,cache=None):
    if type(columns) is not int or columns<1 or set(path)!={"source","plane","steps","frame"}:
        raise ValueError("require a path and positive strip_columns")
    current = pending = None
    try:
        plane,frame = path["plane"],path["frame"]
        step = path["steps"][0]
        streams = {}
        if external_data is not None:
            full,source,streams = external_data
            step,read = _screens(step,full,streams.get(0))
            subcells = step.get("subcells",1)
            if type(subcells) is not int or subcells<1:
                raise ValueError("positive subcell count required")
            current = _Strips(subcells)
            names = {"ex","ey"} if "field_unit_v_m" in plane else {"field"}
            for j in range(full[0]):
                for i in range(0,full[1],columns):
                    width = min(columns,full[1]-i)
                    fields = _read(source,[j,i],width,[names])
                    if not all(_complex_pair(z) for grid in fields.values() for z in grid[0]):
                        raise ValueError("expected complex field pairs")
                    part = _screen(dict(plane,**fields),read(j,i,width))
                    current.append([j,i],part)
            _end(source)
            _end(streams.get(0))
            plane = part
        for index,following in enumerate(path["steps"][1:],1):
            full = step["shape"]
            if not _pair(full,1):
                raise ValueError("invalid intermediate shape")
            subcells = following.get("subcells",1)
            if type(subcells) is not int or subcells<1:
                raise ValueError("positive subcell count required")
            pending = _Strips(subcells)
            next_step,read = _screens(following,full,streams.get(index))
            for j in range(full[0]):
                for i in range(0,full[1],columns):
                    width = min(columns,full[1]-i)
                    def propagate():
                        tile = _path(source=path["source"],plane=plane,frame=frame,steps=[step],
                                     window=([j,i],[1,width]),emitters=current,intermediate=True)
                        return tile["steps"][0]["plane"]
                    raw = propagate() if cache is None else cache(index,j,i,width,propagate)
                    part = _screen(raw,read(j,i,width))
                    pending.append([j,i],part)
            _end(streams.get(index))
            if current is not None:
                current.file.close()
            current,pending = pending,None
            # Only pitch, wavelength, medium and field type are read from this strip.
            plane,frame = part,step["frame"]
            step = next_step
        yield dict(source=path["source"],plane=plane,frame=frame,steps=[step]),current
    finally:
        for cache in (current,pending):
            if cache is not None:
                cache.file.close()


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))


def write_pixels(filename, *, path, pixels, A_W, tile_shape, fine=True):
    """Save a sparse vector detector in one fresh ZIP, with the original path once."""
    import hashlib
    from zipfile import ZipFile, ZIP_DEFLATED
    from .study import engine
    if not _pair(tile_shape,1) or "field_unit_v_m" not in path["plane"]:
        raise ValueError("supply a vector path and positive tile shape")
    _pixel_spec(path,pixels,A_W,fine)
    job = dict(path=path,pixels=pixels,A_W=A_W,tile_shape=tile_shape,fine=fine)
    manifest = dict(schema="os-photonics/pixels/1",engine=engine(),tiles={})
    with ZipFile(filename,"x",compression=ZIP_DEFLATED) as z:
        def save(name,value):
            raw = archive._encode(value)
            z.writestr(name,raw)
            return hashlib.sha256(raw).hexdigest()
        manifest["job_sha256"] = save("job.json",job)
        for window in detector_windows(path,pixels=pixels,A_W=A_W,fine=fine):
            channel = window["channels"][0]["id"]
            for tile in stream(path=window["path"],tile_shape=tile_shape):
                j,i = tile["first"]
                name = f"pixels/{channel}/{j},{i}.json"
                manifest["tiles"][name] = save(name,tile)
        save("manifest.json",manifest)
    return manifest
