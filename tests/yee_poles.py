"""Two-step oscillator jump against a single active edge midpoint recurrence."""
from math import isclose
from os_photonics.yee3d import train, EPS, MU

pole = dict(omega_rad_s=2e15,gamma_s_inv=1e14,delta_epsilon=1.5)
law = dict(omega_rad_s=-2e13,gamma_s_inv=5e12,delta_epsilon=.03)
cell = dict(ijk=[3,2,3],epsilon_r=2,sigma_S_m=2e4,lorentz=[pole])
case = dict(source="synthetic",shape=[6]*3,steps=2,pitch_nm=50,courant=.5,
            drives=[dict(ijk=[3,3,3],axis="x",J_A_m2=[1e15,-1e15])],
            probes=[dict(ijk=[3,3,3],axis="x")],cells=[cell],
            heat=dict(origin_m=[0]*3,end_steps=[1,2],fractions=[.8]))
args = dict(request=case,reference_K=300.,initial_K=[300.],valid_K=[290.,500.],
            slopes=[dict(epsilon_r_K_inv=0.,sigma_S_m_K=0.,lorentz=[law])],feedback=True,
            pulses=[dict(current_scale=1.,cooling_s=[0.])],integrator="exponential",
            thermal=dict(k_W_mK=1.,capacity_J_m3K=1e6))
r = train(**args)
o = r["pulses"][0]["optical"]
dt,dx = o["dt_s"],50e-9
eps,cond = EPS*1.25,5000
w,g,s = pole.values()
strength = EPS*s*w*w
c = dt*strength/2/(1+g*dt/2+(w*dt/2)**2)
first = -1e15*dt/(eps+dt*(cond+c/4)/2)
current = c*first/2
p,v = dt*current,2*current
rise = .8*dt*(cond*(first/2)**2+g*current**2/(4*strength))/1e6
before = (v*v+(w*p)**2)/strength
w,g,s = [pole[k]+rise*law[k] for k in pole]
strength = EPS*s*w*w
work = dx**3*((v*v+(w*p)**2)/strength-before)/8
den = 1+g*dt/2+(w*dt/2)**2
d = cond+dt*strength/(8*den)
rhs = 1e15-4*dt*first/(MU*dx**2)-(v-dt*w*w*p/2)/(4*den)
second = first+dt*(rhs-d*first)/(eps+dt*d/2)
print(work,o["modulation_J"],o["balance_J"],r["heat_J"],r["sampled_peak_K"])
assert isclose(work,o["modulation_J"],rel_tol=1e-10)
assert isclose(second,o["probes"][0]["E_V_m"][1],rel_tol=1e-12)
assert abs(o["balance_J"])<1e-12*o["work_J"]
assert isclose(r["heat_J"],.8*o["dissipated_J"],rel_tol=1e-12)
cell["lorentz"].append(dict(pole,omega_rad_s=1e15))
args["slopes"][0]["lorentz"].append(dict(law,gamma_s_inv=1e13))
o = train(**args)["pulses"][0]["optical"]
assert abs(o["balance_J"])<1e-12*o["work_J"]
