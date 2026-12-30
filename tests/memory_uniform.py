from math import exp
from os_photonics.memory_uniform import bound

case = dict(rates_per_s=[0], amplitudes_K=[3],tail_K=0,initial_K=1,gain=2,tau_s=[1,2])
assert bound(**case)["difference_K"] == 1
assert bound(**dict(case,tau_s=[1,1]))["difference_K"] == 0
assert bound(**dict(case,initial_K=3))["difference_K"] == 0
# Input tail follows the sign of the kernel difference and approaches
# the limiting factor 2 as the record grows.
assert bound(**dict(case,initial_K=3,tail_K=1))["difference_K"] == 1
for r in (.01,.5,1,2,100):
    limit = bound(**dict(case,rates_per_s=[r],initial_K=3))["difference_K"]
    for i in range(100):
        t = i/10
        def output(tau):
            if r*tau == 1:
                return (1+r*t)*exp(-r*t)
            return (exp(-r*t)-r*tau*exp(-t/tau))/(1-r*tau)
        assert 6*abs(output(1)-output(2)) <= limit+1e-14
