"""Dispersive return between ordered shell modes and a composite Yee body."""
import json
import math
from pathlib import Path
import sys

from . import patch_delay as delay, patch_conjugate, patch_motion
from .rcwa import _real, np


def _pair(z):
    return [z.real,z.imag]


def _path(path,dt):
    if set(path)!={"delay_s","phase_rad","poles"}:
        raise ValueError("each mode needs delay_s, extra phase_rad and poles")
    n = _real(path["delay_s"])/dt
    if not 2<=n<2**48:
        raise ValueError("delay must span at least one full step (two half steps) and be numerically resolvable")
    k = math.floor(n)
    f = n-k
    # First-order Thiran section. Skip the singular zero-fraction limit.
    poles = [complex((f-1)/(1+f))] if f else []
    for p in path["poles"]:
        if len(p)!=2:
            raise ValueError("give real/imaginary pole pairs")
        poles.append(complex(*[_real(x,False) for x in p]))
    phase = _real(path["phase_rad"],False)
    factor = complex(math.cos(phase),math.sin(phase))
    for p in poles:
        if abs(p)>=1:
            raise ValueError("allpass poles must be inside unit disk")
        factor *= (1-p)/(1-p.conjugate())
    return k,poles,factor,int(bool(f))


def response(*,path,step_s,offset_rad_s):
    """Sample one path relative to its line's common carrier phase."""
    dt = _real(step_s)/2
    k,poles,factor,_ = _path(path,dt)
    values = []
    for omega in offset_rad_s:
        angle = _real(omega,False)*dt
        if not abs(angle)<math.pi:
            raise ValueError("offset must lie strictly within the half-step Nyquist band")
        w = complex(math.cos(angle),math.sin(angle))
        h = factor*complex(math.cos(k*angle),math.sin(k*angle))
        gd,gdd = k*dt,0.
        for p in poles:
            h *= (w-p.conjugate())/(1-p*w)
            den = abs(1-p*w)**2
            slope = dt*(1-abs(p)**2)/den
            gd += slope
            gdd -= 2*dt*slope*(p*w).imag/den
        values.append(dict(offset_rad_s=omega,transfer=_pair(h),group_delay_s=gd,gdd_s2=gdd))
    return values


def _next(config,state,outgoing):
    count,poles,factor,_ = config
    fifo = state["fifo"]
    x = complex(*fifo[0]) if len(fifo)==count else 0j
    memory = []
    for p,m in zip(poles,state["memory"]):
        u = complex(*m)
        a = math.sqrt(1-abs(p)**2)
        memory.append(_pair(a*x+p*u))
        x = a*u-p.conjugate()*x
    return _pair(factor*x),dict(fifo=(fifo+[outgoing])[-count:],memory=memory)


class _Link:
    def prepare(self,job,dt):
        self.paths = job["paths"]
        lines = job["case"]["lines"]
        if ("delay_steps" in job or len(self.paths)!=len(lines) or
                any(len(row)!=len(line["external"]["modes"]) for row,line in zip(self.paths,lines))):
            raise ValueError("replace delay_steps with one path per line and mode")
        self.config = [[_path(path,dt) for path in row] for row in self.paths]
        sites = job["case"]["sites"]
        self.receiver = job["receiver_sites"]
        if (not self.receiver or any(type(i)!=int or not 0<=i<len(sites) for i in self.receiver)
                or len(set(self.receiver))!=len(self.receiver)):
            raise ValueError("supply distinct zero-based receiver site indices")

    def empty(self):
        return [[[dict(fifo=[],memory=[[0.,0.]]*len(c[1])) for c in row]
                 for row in self.config] for _ in range(2)]

    def _tick(self,state,step=None):
        output = None if step is None else [
            step["coarse_outgoing_sqrt_W"],
            [r["ports"]["outgoing_sqrt_W"] for r in step["ledger"]["lines"]]]
        waves,updated = [],[]
        for level,table in enumerate(state):
            waves.append([])
            updated.append([])
            for i,row in enumerate(table):
                pairs = [_next(self.config[i][j],cell,None if output is None else output[level][i][j])
                         for j,cell in enumerate(row)]
                waves[-1].append([p[0] for p in pairs])
                updated[-1].append([p[1] for p in pairs])
        return waves,updated

    def arrivals(self,state):
        # Every FIFO holds at least two samples, so both arrivals are known.
        early,tmp = self._tick(state)
        late,_ = self._tick(tmp)
        return early,late

    def advance(self,state,a,b):
        _,mid = self._tick(state,a)
        return self._tick(mid,b)[1]

    def energy(self,state,dt):
        def norm(x):
            return dt*math.fsum(a*a+b*b for a,b in x)
        paths = []
        for i,row in enumerate(state[1]):
            paths.append([])
            for j,cell in enumerate(row):
                split = self.config[i][j][3]
                m = cell["memory"]
                paths[-1].append(dict(fifo_J=norm(cell["fifo"]),fractional_J=norm(m[:split]),
                                      dispersive_J=norm(m[split:])))
        def total(key):
            return math.fsum(p[key] for row in paths for p in row)
        return dict(paths=paths,in_flight_J=total("fifo_J")+total("fractional_J"),
                    dispersive_J=total("dispersive_J"))

    def receive(self,step,fields,tets):
        data,results = fields
        mask = [i for i,p in enumerate(data["parts"]) if p["box"] in self.receiver]
        nodes = np.unique(tets.reshape(-1,6,4)[self.receiver])
        ledger = step["ledger"]
        def subtotal(key):
            return math.fsum(ledger[key][i] for i in self.receiver)
        ledger["receiver"] = dict(sites=self.receiver,nodes=nodes.tolist(),
            used_K=np.asarray(step["used_K"])[nodes].tolist(),
            mapped_W=subtotal("site_mapped_W"),omitted_W=subtotal("site_omitted_W"),
            absorbed_by_line_W=[math.fsum(r["fine"]["part_W"][i] for i in mask) for r in results])


def _run(job,directory=None,pairs=None,initial=None):
    report = delay._run(job,directory,pairs,initial,link=_Link())
    e = report["energy"]
    for name in ("mapped","omitted"):
        e["receiver_"+name+"_J"] = math.fsum(
            s["duration_s"]*s["ledger"]["receiver"][name+"_W"] for s in report["history"])
    e["path_residual_J"] = e["flight_change_J"]-e["in_flight_J"]-e["dispersive_J"]
    return report


def solve(**job):
    return _run(job)


def write(directory,*,pairs=None,**job):
    Path(directory).mkdir()
    return _run(job,Path(directory),pairs)


def resume(directory,*,pairs=None,**job):
    if not Path(directory).is_dir():
        raise FileNotFoundError(directory)
    return _run(job,Path(directory),pairs)


def redrive(directory,*,intervals,destination=None):
    first = next(patch_conjugate._checkpoints(Path(directory)),None)
    if first is None or "paths" not in first[2]["original"]:
        raise ValueError("a dispersive link archive is required")
    _,path,m = first
    job = dict(m["original"],intervals=intervals)
    initial = patch_motion.read(path,0)["results"]
    if destination is not None:
        destination = Path(destination)
        destination.mkdir()
    return _run(job,destination,initial=initial)


def example():
    job = delay.example()
    del job["delay_steps"]
    case = job["case"]
    case["source"] = "synthetic finite plate with a separate near-field absorber"
    case["axes_nm"][2].extend([105,145])
    job["receiver_sites"] = [len(case["sites"])]
    case["sites"].append(dict(ijk=[1,0,4],material=3))
    case["clamp_nodes"].extend([[i,j,5] for i in (1,2) for j in (0,1)])
    job["laws"].append(dict(job["laws"][0]))
    for line in case["lines"]:
        line["indices"].append([2.1,.18])
    job["initial_node_K"] = [300.]*len(patch_conjugate.nodes_nm(**job))
    job["physics_source"] = "OS Physics e9cf20f7f88c7a686d5ab54d9f195a32586a1c78"
    job["paths"] = [[dict(delay_s=d*1e-9,phase_rad=.1*j,poles=[[.3,.2*(-1)**j]])
                     for j,d in enumerate(row)] for row in ((.62,.79),(.88,.71))]
    job["window"][1] = [2,1,4]
    for row in job["intervals"]:
        row["steps"] = 1
    return job


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
