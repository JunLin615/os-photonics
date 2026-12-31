"""Open mass transport and a delayed sampled guide with a driven modulator."""
from copy import deepcopy
import math

from . import hybrid_elastic as elastic
from .hybrid_facet import np



class _Loop:
    def __init__(self,case,delay_s,friction,slip_m_s):
        self.h = h = case["intervals"][0]["duration_s"]
        if (not 0<h<math.inf or not 0<delay_s<math.inf or not 0<slip_m_s<math.inf
                or any(item["duration_s"]!=h for item in case["intervals"])
                or any(not 0<=mu<math.inf for mu in friction)):
            raise ValueError("uniform positive time grid, delay, slip speed and nonnegative friction")
        self.delay = round(delay_s/h)
        self.rho = complex(*case["reflection"])
        self.history = {}
        self.base = np.array(case["mass_kg"],float)
        if not np.isfinite(self.base).all() or min(self.base)<=0:
            raise ValueError("positive dry masses")
        self.mu,self.speed = friction,slip_m_s
        self.direct = h*sum(np.sum(np.square(line["incident"])) for line in case["receiver"]["lines"])

    def material_state(self,case,data,grid):
        active = deepcopy(case)
        nx,ny,n = grid["shape"]
        dz = grid["spacing_m"][2]
        self.shape = n,ny,nx
        self.volume = math.prod(grid["spacing_m"])
        m = data["materials"]
        f = np.array([a["fraction"] for a in m]).reshape(len(m),n,-1).sum(axis=2)
        density,dn,scale = np.array([[a["density_kg_m3"],a["delta_n"],a["photo_scale"]]
                                     for a in m],float).T
        if not np.isfinite([density,dn,scale]).all() or min(density)<=0:
            raise ValueError("positive constituent densities and finite optical laws")
        mass = self.base+self.volume*(density@f)
        # Homogenize over the cold axial extent of each bonded section.
        band = active["band"]
        params = band["parameters"]
        layers = params["layers"]
        bounds = [band["exterior_planes_nm"][0],0.,
                  *np.cumsum([a["length_nm"] for a in layers]),band["exterior_planes_nm"][1]]
        z = grid["origin_m"][2]+dz*np.arange(n)
        laws = active["settings"]["lead_mechanics"]["shared"]["laws"]
        guides = [params["left"],*[a["guide"] for a in layers],params["right"]]
        self.state = dict(mass_kg=mass.tolist(),sections=[])
        for j,(a,b,guide,law) in enumerate(zip(bounds,bounds[1:],guides,laws)):
            if law is None:
                continue
            overlap = np.maximum(0,np.minimum(z+dz,b*1e-9)-np.maximum(z,a*1e-9))
            if not math.isclose(sum(overlap),(b-a)*1e-9,rel_tol=1e-9):
                raise ValueError("thermal window must span the cold guided sections")
            amount = f@overlap
            weights = amount/amount.sum()
            index = float(guide["n_core"]+dn@weights)
            factor = float(scale@weights)
            changed = dict(guide,n_core=index)
            if j in (0,len(guides)-1):
                params["left" if not j else "right"] = changed
            else:
                layers[j-1]["guide"] = changed
            laws[j] = dict(law,samples=[[nm,(factor*np.asarray(p)).tolist()] for nm,p in law["samples"]])
            self.state["sections"].append(dict(section=j,fractions=weights.tolist(),
                                               n_core=index,photo_scale=factor))
        return mass,active

    def transfer(self,materials,move,gap,leaving):
        """Transport xyz momentum and kinetic energy with the CT overlap matrix."""
        v = self.velocity
        p = self.base[:,None]*v
        self.end_mass = self.base.copy()
        self.kinetic = self.base*(v*v).sum(axis=1)/2
        self.flux = 0.
        for a in materials:
            m = self.volume*a["density_kg_m3"]
            w = np.array(a["inlet_m_s"],float)
            if w.shape!=(3,) or not np.isfinite(w).all():
                raise ValueError("one finite inlet velocity per constituent")
            old = m*np.array(a["fraction"]).reshape(self.shape)
            add = (m*a["inlet_fraction"]*gap).sum(axis=(1,2))
            def carry(value):
                return move(old*value[:,None,None]).sum(axis=(1,2))
            self.end_mass += carry(np.ones(len(v)))+add
            p += np.stack([carry(component) for component in v.T],axis=1)+add[:,None]*w
            energy = (v*v).sum(axis=1)/2
            self.kinetic += carry(energy)+add*(w@w)/2
            self.flux += add.sum()*(w@w)/2-(old*leaving*energy[:,None,None]).sum()
        self.velocity = p/self.end_mass[:,None]

    def equilibrate(self,moved):
        heat = np.maximum(0,self.kinetic-self.end_mass*(self.velocity**2).sum(axis=1)/2)
        capacity = np.array(moved["capacity_J_K"]).reshape(self.shape)
        delta = heat/capacity.sum(axis=(1,2))
        T = np.array(moved["temperature_K"]).reshape(self.shape)+delta[:,None,None]
        moved.update(temperature_K=T.ravel().tolist(),mass_kg=self.end_mass.tolist(),
                     mixing_J=heat.tolist())
        return self.flux,heat.sum()

    def contact(self,P,states):
        if len(states)!=len(self.mu):
            raise ValueError("one friction coefficient per stop")
        D = np.diff(P,axis=0)
        def shear(mean,u,h):
            speed = D@u.reshape(-1,3)[:,:2]
            loads = iter(mean)
            bound = np.array([mu*sum(next(loads) for node in s["nodes"])
                              for mu,s in zip(self.mu,states)])
            F = -bound[:,None]*speed/np.sqrt((speed**2).sum(axis=1)+self.speed**2)[:,None]
            return np.c_[D.T@F,np.zeros(D.shape[1])].ravel(),(-h*(F*speed).sum(axis=1)).tolist()
        return dict(_shear=shear)

    def arrival(self,j,item):
        self.j = j
        self.mod = complex(*item["modulation"])
        if not math.isfinite(abs(self.mod)):
            raise ValueError("finite driven modulation")
        return self.history.get(j,{}),self.rho*self.mod

    def launch(self,step,history,endpoint):
        step["mixture"] = self.state
        def energy(packet):
            return self.h*sum(float(np.vdot(w,w).real) for _,w in packet.values())
        before = sum(map(energy,self.history.values()))
        step["flight"] = dict(start_J=before,endpoint=endpoint)
        if endpoint:
            return
        arriving = energy(self.history.pop(self.j,{}))
        self.history[self.j+self.delay] = history
        after = sum(map(energy,self.history.values()))
        lost = self.h*sum(a["lost_basis_W"]+a["excluded_W"] for a in step["feedback"])
        coupled = (arriving-lost)*abs(self.rho)**2
        rejected = arriving-lost-coupled
        modulation = coupled*(abs(self.mod)**2-1)
        interference = self.h*sum(a["interference_W"] for a in step["feedback"])
        escaped = self.h*sum(a["net_escape_W"] for a in step["port_power"])
        absorbed = self.h*sum(a["absorbed_W"] for a in step["port_power"])
        balance = before+self.direct+interference+modulation-after-lost-rejected-escaped-absorbed
        step["flight"].update(arriving_J=arriving,end_J=after,launch_J=energy(history),
            direct_J=self.direct,interference_J=interference,modulation_J=modulation,
            unmatched_or_excluded_J=lost,rejected_J=rejected,escape_J=escaped,
            absorbed_J=absorbed,balance_J=balance)


def solve(*,delay_s,friction,slip_m_s,**case):
    """Uniform, causal grid. A fractional round trip remains unresolved."""
    if np is None:
        return dict(status="missing_dependency",package="numpy")
    loop = _Loop(case,delay_s,friction,slip_m_s)
    if loop.delay<1 or not math.isclose(loop.delay*loop.h,delay_s,rel_tol=1e-12):
        return dict(status="unresolved_delay",delay_s=delay_s,steps=[])
    out = elastic.solve(**case,_flow=loop)
    out.update(delay_s=delay_s,pending=[dict(arrival_s=j*loop.h,lines=[
        dict(frequency_Hz=hz,side=side,H=H.tolist(),wave_sqrt_W=elastic.chain._pairs(w))
        for (hz,side),(H,w) in packet.items()]) for j,packet in loop.history.items()])
    return out


def example():
    case = elastic.example()
    case.update(physics_source="OS Physics 764f89b54e29fc1fdc2b8b5a288bfebc0af635ec",
                delay_s=1e-10,friction=[.08,.12],slip_m_s=.05)
    for i,m in enumerate(case["materials"]):
        m.update(density_kg_m3=2000+500*i,delta_n=.04*i-.02,photo_scale=.6+.8*i,
                 inlet_m_s=[.2*i,0,0])
    case["intervals"].append(deepcopy(case["intervals"][-1]))
    for a in case["intervals"]:
        a.update(modulation=[1.05,.2])
    return case


if __name__=="__main__":
    import sys
    import json
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
