"""Six-point positive deposition with an independent Physics solve. #7 8238350419."""
import json
import numpy as np
from os_physics import solve
from os_photonics.top_moment import response
from os_photonics.top_remainder import bounds
from os_photonics.cooling_cells import deposit


def network(boxes,n):
    h = 1e-6/n
    loads = np.zeros((n,n,n))
    np.add.at(loads,tuple(np.floor(boxes["points_m"].T/h).astype(int)),boxes["power_W"])
    grid = dict(shape=[n]*3,spacing_m=[h]*3,frame="bench",k_W_mK=1.,
                faces={"z-":{"temperature_K":300.}})
    data = solve(dict(kind="thermal",grid=grid,power_W=(1e8*loads).ravel(order="F").tolist()))
    top = (np.reshape(data["temperature_K"],(n,n,n),order="F")[:,:,-1]-300)/1e8
    return top,sum(data["environment_W"])/1e8-3e-12


def study():
    src = dict(points_m=[[.213e-6,.381e-6,.711e-6],[.815e-6,.647e-6,.328e-6],
                         [.495e-6,.178e-6,.512e-6]],power_W=[1e-12]*3)
    for n in (16,24,32,64):
        boxes = deposit(**src,length_m=1e-6,cells=n,method="gaussian5")
        if n==16:
            top,balance = network(boxes,n)
        for mode in ((0,0),(1,0),(0,1),(1,1),(2,0),(2,2),(3,1),(3,3)):
            case = dict(mode=mode,conductivity_W_mK=1.,length_m=1e-6)
            loads = dict(points_m=boxes["points_m"],power_W=boxes["power_W"])
            truth = response(**case,**src)
            centers = response(**case,**loads)
            grid = response(**case,**loads,cells=n)
            limit = bounds(**case,total_W=3e-12,method="gaussian5",cells=n)
            assert abs(centers-truth)<=limit["deposition_K"]+1e-20
            out = dict(n=n,mode=mode,truth_K=truth,centers_K=centers,grid_K=grid,
                       uniform=limit["deposition_K"]<=1e-12,within=abs(centers-truth)<=1e-12,**limit)
            if n==16:
                phase = np.pi*(np.arange(n)+.5)/n
                raw = float(np.cos(mode[0]*phase)@top@np.cos(mode[1]*phase)/n**2)
                assert abs(raw-grid)<=1e-16 and abs(balance)<=1e-24
                out.update(physics_K=raw,balance_W=balance,corrected_K=raw+(centers-grid))
            yield out


if __name__=="__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False),flush=True)
