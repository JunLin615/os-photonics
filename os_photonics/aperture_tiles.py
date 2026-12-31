"""Independent final observation windows, with full input for archive replay."""
import json
import sys
from contextlib import contextmanager
from tempfile import TemporaryFile

from .finite_aperture import _sources
from .aperture_path import _screen

from . import archive
from .aperture_path import _path


def _pair(values, lower):
    return (isinstance(values,list) and len(values)==2
            and all(type(v) is int and v >= lower for v in values))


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


@contextmanager
def _spool(path,columns):
    if type(columns) is not int or columns<1 or set(path)!={"source","plane","steps","frame"}:
        raise ValueError("require a path and positive strip_columns")
    current = pending = None
    try:
        plane,frame = path["plane"],path["frame"]
        step = path["steps"][0]
        for following in path["steps"][1:]:
            full = step["shape"]
            if not _pair(full,1):
                raise ValueError("invalid intermediate shape")
            subcells = following.get("subcells",1)
            if type(subcells) is not int or subcells<1:
                raise ValueError("positive subcell count required")
            pending = _Strips(subcells)
            screens = {k:following[k] for k in ("mask","jones") if k in following}
            for grid in screens.values():
                if len(grid)!=full[0] or any(len(row)!=full[1] for row in grid):
                    raise ValueError("screen must match intermediate grid")
            for j in range(full[0]):
                for i in range(0,full[1],columns):
                    width = min(columns,full[1]-i)
                    tile = _path(source=path["source"],plane=plane,frame=frame,steps=[step],
                                 window=([j,i],[1,width]),emitters=current,intermediate=True)
                    screen = {k:[grid[j][i:i+width]] for k,grid in screens.items()}
                    part = _screen(tile["steps"][0]["plane"],screen)
                    pending.append([j,i],part)
            if current is not None:
                current.file.close()
            current,pending = pending,None
            # Only pitch, wavelength, medium and field type are read from this strip.
            plane,frame = part,step["frame"]
            step = {k:v for k,v in following.items() if k not in screens}
        yield dict(source=path["source"],plane=plane,frame=frame,steps=[step]),current
    finally:
        for cache in (current,pending):
            if cache is not None:
                cache.file.close()


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
