"""Independent final observation windows, with full input for archive replay."""
import json
import sys

from . import archive
from .aperture_path import _path


def _pair(values, lower):
    return (isinstance(values,list) and len(values)==2
            and all(type(v) is int and v >= lower for v in values))


def solve(*, path, first, shape):
    full = path["steps"][-1]["shape"]
    if (set(path) != {"source","plane","frame","steps"} or not _pair(first,0)
            or not _pair(shape,1) or not _pair(full,1)
            or any(i+n>m for i,n,m in zip(first,shape,full))):
        raise ValueError("require a nonempty final-plane window inside the target")
    result = _path(**path,window=(first,shape))["steps"][-1]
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


def stream(*, path, tile_shape):
    """Compute intermediate stops once and yield final tiles in row-major order."""
    for args in _windows(boundary(path),tile_shape):
        yield solve(**args)


def write(filename, *, path, tile_shape, project=None, reuse=False, share_paths=False):
    """Use one archive case per window. A failed tile does not suppress later tiles."""
    if type(reuse) is not bool:
        raise ValueError("reuse must be boolean")
    prepared = boundary(path) if reuse else path
    windows = _windows(prepared,tile_shape)
    first = next(windows)

    def rows():
        from itertools import chain
        if reuse and len(path["steps"]) > 1:
            yield dict(id="upstream",request=dict(utility="aperture_path",
                       arguments=dict(path,steps=path["steps"][:-1])),paths=[["status"]])
        for args in chain([first],windows):
            j,i = args["first"]
            yield dict(id=f"{j},{i}",request=dict(utility="aperture_tiles",arguments=args),
                       paths=[["first"],["shape"],["full_shape"],["status"]])
    return archive.write(filename,rows(),source=path["source"],project=project,share_paths=share_paths)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
