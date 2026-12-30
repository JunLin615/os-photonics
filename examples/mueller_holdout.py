"""Synthetic reflected p/s powers in a separate analyzer check."""
from os_photonics.mueller_holdout import compare


def example(x=.2):
    fit = dict(elements=[.8,.4,.5,.5,0,0],source="synthetic six entries",
               entry_box=[[.8,.8],[0,.8],[.5,.5],[.5,.5],[0,0],[0,0]])
    def reading(incident,co,cross):
        def pair(w):
            return [w,w]
        return dict(incident_W=pair(incident),
                    co_W=pair(.9*incident*(co+.05*cross)),
                    cross_W=pair(.9*incident*(cross+.05*co)))
    check = dict(source="synthetic separate exposure pair",matched=True,saturated=False,
                 leak_over_parallel=[.05,.05],p=reading(.001,.9-x,x),s=reading(.00025,.1,0))
    return dict(fit=fit,holdout=check)


if __name__=="__main__":
    data = example()
    answer = compare(**data)
    assert answer["status"]=="ratio_overlap"
    assert max(abs(v-.6) for v in answer["m22"])<1e-12
    assert compare(**example(.4))["status"]=="incompatible"
    obs = data["holdout"]
    obs["s"]["incident_W"] = [.001,.001]
    wrong = compare(**data)["cross_power_fraction"]
    assert abs(wrong[0]-.2/.925)<1e-12
    obs["s"]["incident_W"] = [.00024,.00026]
    obs["leak_over_parallel"] = [.04,.06]
    uncertain = compare(**data)["intersection"]
    assert uncertain[0]<.2<uncertain[1]<.22
    obs["p"]["incident_W"] = [0,.001]
    assert compare(**data)["status"]=="unresolved"
    print("Analyzer holdout",answer["m22"],wrong,uncertain)
