"""Read a trusted coating workflow study without installing either solver."""
import json
import math
import sys


def powers(stack, ray, pol):
    """Lossless isotropic, real constant indices, all layers propagating."""
    if set(stack)-{"substrate_n","incident_n","layers","task"} or stack.get("task","film")!="film":
        raise ValueError("need coherent front film only")
    n0 = stack.get("incident_n",1.)
    x = n0*math.sin(math.radians(ray["angle_deg"]))

    def medium(n):
        if type(n) not in (float,int) or not abs(x)<n<math.inf:
            raise ValueError("require positive real indices with propagating waves")
        q = math.sqrt(n*n-x*x)
        return q, q if pol=="s" else n*n/q

    _, ya = medium(n0)
    _, yb = medium(stack["substrate_n"])
    e,h = 1.,yb
    for layer in reversed(stack["layers"]):
        q,y = medium(layer["n"])
        d = math.tau*q*layer["thickness_nm"]/ray["wavelength_nm"]
        c,s = math.cos(d),-1j*math.sin(d)
        e,h = c*e+s*h/y,c*h+s*y*e
    t = 2*ya/(ya*e+h)
    return abs(t*e-1)**2, abs(t)**2*yb/ya


def read(study):
    job = study["input"]
    if job["utility"]!="workflow":
        raise ValueError("expected workflow study")
    bands, = [s["arguments"]["bands"] for s in job["arguments"]["steps"]
              if s["call"]=="kernel.coating_batch"]
    out = []
    for product in study["result"]["results"]["receiver"]["products"]:
        if len(bands)!=len(product["bands"]):
            raise ValueError("band count mismatch")
        for band, record in zip(bands,product["bands"]):
            if band["id"]!=record["id"] or record["uncovered_W"] or not band["rays"]:
                raise ValueError("need aligned, fully covered bands")
            rows = []
            for ray in band["rays"]:
                if set(ray)-{"wavelength_nm","angle_deg","polarization","power_W"}:
                    raise ValueError("use plain incident rays")
                pol = ray["polarization"]
                if pol not in ("s","p","unpolarized"):
                    raise ValueError("unexpected polarization")
                states = "sp" if pol=="unpolarized" else pol
                for state in states:
                    rows.append([p*ray["power_W"]/len(states)
                                 for p in powers(product["model"],ray,state)])
            r,t = map(math.fsum,zip(*rows))
            out.append(dict(product=product["id"], band=band["id"], R_W=r,T_W=t,
                            delta_R_W=r-record["known_R_W"],delta_T_W=t-record["known_T_W"]))
    if not out:
        raise ValueError("no retained products to compare")
    return out


if __name__=="__main__":
    print(json.dumps(read(json.load(sys.stdin)),allow_nan=False))
