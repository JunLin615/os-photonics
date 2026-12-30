"""Synthetic, without any material or angle inference from a public sample."""
from math import atan, degrees

from os_photonics import session
from os_photonics.reflected_mueller import average, rotate, registered_norm


def crystal(sign):
    layer = dict(axis=[1,sign,0],n_o=1.5,n_e=2.,thickness_nm=120.)
    return dict(weight=1,stack=dict(source="synthetic",substrate_n=[3.7,.12],
                                    wavelength_nm=600,angle_deg=30,layers=[layer]))


if __name__=="__main__":
    with session() as run:
        def read(samples,basis="tangential"):
            return average(samples=samples,source="synthetic",reflected_p=basis,
                           minimum_return=1e-12,run=run)
        angles = [0,degrees(atan(1.5))]
        rays = [dict(weight=1,stack=dict(substrate_n=1.5,wavelength_nm=600,angle_deg=a))
                for a in angles]
        data = read(rays)
        brewster = (1.25/3.25)**2/2
        assert abs(data["elements"][0]+brewster/(.04+brewster))<1e-12
        assert abs(data["elements"][0]+.5)>.1
        assert read([dict(weight=1,stack=dict(substrate_n=1,wavelength_nm=600))])["status"]=="unresolved"
        one = read([crystal(1)])
        mixed = read([crystal(1),crystal(-1)])
        assert max(abs(a-b) for a,b in zip(one["elements"],mixed["elements"]))<1e-12
        assert one["cross_block_norm"]>1 and mixed["cross_block_norm"]<1e-12
        assert abs(one["cross_power_fraction"]-mixed["cross_power_fraction"])<1e-12
        # Independent conversion check using both crossed Jones entries.
        raw = run(dict(crystal(1)["stack"],task="oblique"))["result"]["r"]
        c = 3**.5/2
        crossed = abs(complex(*raw[0][1])/c)**2+abs(complex(*raw[1][0])*c)**2
        assert abs(crossed/(2*one["matrix"][0][0])-one["cross_power_fraction"])<1e-12
        reversed_frame = read([crystal(1)],"reversed")
        for i,(x,y) in enumerate(zip(one["elements"],reversed_frame["elements"])):
            assert abs(x-(y if i<2 else -y))<1e-12
        print("Returned weights",data["return_weights"],data["elements"][0])
        print("Opposite axes",one["cross_block_norm"],mixed["cross_block_norm"],
              mixed["cross_power_fraction"],mixed["elements"])

        # The isotropic reference has M12=-1 at Brewster incidence.
        # Independent signed double-angle reference readout.
        from math import radians,cos,sin
        pair = [-cos(radians(14)),sin(radians(14))]
        ref = rotate(read([rays[1]])["normalized"],7.)
        assert max(abs(a-b) for a,b in zip(ref[0][1:3],pair))<1e-12
        def check(m,r=.002):
            return registered_norm(matrix=m,matrix_error=.001,reference_qu=pair,
                                   reference_error=r,source="synthetic common axes")
        diagonal = check(ref)
        assert diagonal["apparent_norm"]>.3 and diagonal["range"][0]==0
        assert diagonal["range"][1]<.01
        assert check(ref,1.1)["status"]=="unresolved"
        rotated = rotate(one["normalized"],7.)
        nonzero = check(rotated)
        a,b = nonzero["range"]
        assert 1<a<one["cross_block_norm"]<b
        assert abs(nonzero["offset_deg_mod90"]-7)<1e-12
        print("Registered norm",diagonal["range"],nonzero["range"])

        # Separate generator and analyzer frame offsets, using the
        # isotropic reference row and column independently.
        output = [-cos(radians(-22)),sin(radians(-22))]
        split = rotate(read([rays[1]])["normalized"],7.,-11.)
        assert max(abs(split[i][0]-output[i-1]) for i in (1,2))<1e-12
        def calibrate(m,error=.003):
            return registered_norm(matrix=m,matrix_error=.001,reference_qu=pair,
                                   reference_error=.002,output_qu=output,
                                   output_error=error,segments=12,source="two frames")
        corrected = calibrate(split)
        assert check(split)["range"][0]>.5
        assert corrected["range"][0]==0 and corrected["range"][1]<.01
        assert abs(corrected["output_deg_mod90"]-79)<1e-12
        assert calibrate(split,1.1)["status"]=="unresolved"
        independent = calibrate(rotate(one["normalized"],7.,-11.))
        lo,hi = independent["range"]
        for dx,dy in ((.03,-.064),(-.055,.042),(.02,.079),(0.,0.)):
            m = rotate(one["normalized"],dx,dy)
            value = sum(m[i][j]**2 for i in range(4) for j in range(4)
                        if (i<2)!=(j<2))**.5
            assert 1<lo<=value<=hi
        print("Separate frames",check(split)["range"],corrected["range"],[lo,hi])

        # Fit independent analyzer powers in the misregistered frame.
        # Keep one input/analyzer combination out of the fit.
        raw_matrix = rotate(one["matrix"],7.)
        states = [[1,int(i==1),int(i==2),int(i==3)] for i in range(4)]
        def row(s,generator,analyzer,split):
            power = sum(a*raw_matrix[i][j]*b/2 for i,a in enumerate(analyzer)
                        for j,b in enumerate(generator))
            return dict(id=s,incident_W=generator,response=[a/2 for a in analyzer],
                        power_W=power,sigma_W=1e-6,split=split)
        rows = [row(f"{i}.{j}",g,a,"fit") for i,g in enumerate(states) for j,a in enumerate(states)]
        rows.append(row("reserved",[1,0,0,-1],[1,-1,0,0],"holdout"))
        result = run(dict(task="mueller",source="synthetic",instrument="ideal",
                          specimen="tilted axes",kind="synthetic",observations=rows,
                          fit_radius=4.))["result"]
        fit = result["normalized"]
        assert result["holdout_chi2"]<1e-12 and fit["status"]=="bounded"
        corrected = registered_norm(matrix=fit["matrix"],matrix_error=fit["matrix_error"],
                                    reference_qu=pair,reference_error=.002,source="synthetic")
        assert corrected["range"][0]>1
        print("Power fit",fit["gain"],fit["matrix_error"],corrected["range"])

        mean = dict(id="mean",split="fit",incident_W=[1,0,0,0],
                    response=[1,0,0,0],sigma_W=.01,power_W=.30)
        for state,expected in [([1,1,0,0],[0,.62]),([1,0,0,0],[.29,.31])]:
            held = dict(mean,id="probe",split="holdout",incident_W=state,power_W=.45)
            limited = run(dict(task="physicalfit",source="synthetic",instrument="ideal",
                               specimen="unknown",kind="synthetic",observations=[mean,held],
                               fit_radius=1,predict_id="probe"))["result"]
            assert limited["status"]=="rank_deficient"
            interval = limited["prediction"]["range_W"]
            assert max(abs(x-y) for x,y in zip(interval,expected))<1e-6
            print("Rank-one receiver",state,interval)

        target = dict(id="p",incident_W=[1,1,0,0],response=[1,0,0,0])
        for state,gain in [([1,0,0,0],1.),([1,-1,0,0],-1.)]:
            probe = dict(target,id="extra",incident_W=state,gain=gain,
                         error_W=.01,source="synthetic meter")
            design = dict(task="physicalfit",source="synthetic",instrument="ideal",
                          specimen="same sample",observations=[mean],kind="synthetic",
                          receiver=target,control=probe,fit_radius=1)
            plan = run(design)["result"]["prediction"]["control"]
            if gain<0:
                assert plan["maximum_width_W"]<.060001
            else:
                assert plan["unresolved_width_W"]>.6199
            print("Planned measurement",state,plan["maximum_width_W"],plan["unresolved_width_W"])

        for angle in (1.,5.):
            probe = dict(target,id="s",incident_W=[1,-1,0,0],gain=-1.,
                         generator_angle_error_deg=angle,error_W=.01,source="synthetic")
            control = run(dict(design,control=probe))["result"]["prediction"]["control"]
            assert (control["maximum_width_W"]<.10)==(angle==1.)
            print("Control azimuth",angle,control["maximum_width_W"])
