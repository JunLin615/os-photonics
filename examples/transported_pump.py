"""Synthetic discrete pump cone. Compare transported power bounds with direct rays."""
import math

from os_photonics import powercells, session


def main():
    layers = [dict(n=n,thickness_nm=532/(4*math.sqrt(n*n-.5))) for n in [2.2,1.45]*6]
    stack = dict(substrate_n=1.5,layers=layers)
    az = math.radians(23)
    inward = [v/math.sqrt(2) for v in (math.cos(az),math.sin(az),1.)]
    assert powercells.transported_p(inward,inward)==(0.,[1.,0.,0.])
    with session() as run:
        def cone(state):
            line = dict(band="pump",wavelength_nm=532,stokes_W=[1.,*state])
            q = dict(task="cone",source="synthetic",stack=stack,tilt_deg=45,azimuth_deg=23,
                     half_angle_deg=8,edge_irradiance=.2,rings=2,azimuths=8,lines=[line],
                     summary=False)
            return run([q])[0]["result"]

        zero = cone([0,0,0])
        cells,rays,axes,queries = [],[],[],[]
        for sample in zero["lines"][0]["samples"]:
            theta,axis = powercells.transported_p(sample["k"],inward)
            assert abs(theta-sample["angle_deg"])<1e-11
            axes.append(axis)
            rays.append(dict(wavelength_nm=532,angle_deg=theta,polarization="unknown",
                             power_W=sample["incident_stokes_W"][0]))
            for pol in "sp":
                queries.append(dict(stack,task="film",wavelength_nm=532,angle_deg=theta,
                                    polarization=pol))
        for q,row in zip(queries,run(queries)):
            t = row["result"]["T"]
            cells.append(dict(range_nm=[532,532],angle_range_deg=[q["angle_deg"]]*2,
                              polarization=q["polarization"],
                              box=dict(T=[t,t],R=[1-t,1-t],A=[0,0])))
        table = dict(format="front-film-rta-1",source="synthetic six-pair point table",cells=cells)
        shared = dict(source="shortest rotation from +z, inward tilt 45 azimuth 23 deg",
                      p_axes=axes)
        bound = powercells.read(table,rays,shared_stokes=shared,weights=dict(T=1,R=0,A=0))
        assert not bound["uncovered"] and len(rays)==16
        for i,key in enumerate(("lower_stokes","upper_stokes")):
            actual = cone(bound[key])["bands"]["pump"]["transmitted_W"]
            assert abs(actual-bound["T_W"][i])<1e-12
        assert abs(sum(bound["T_W"])/2-zero["bands"]["pump"]["transmitted_W"])<1e-12
        free = powercells.read(table,rays)["T_W"]
        assert free[0]<bound["T_W"][0]<bound["T_W"][1]<free[1]
        print("Transported pump W",free,bound["T_W"],bound["upper_stokes"])


if __name__=="__main__":
    main()
