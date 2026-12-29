'use strict';

const bragg = require('../os_photonics/bragg.cjs');
const solve = (sections,side) => bragg({wavelength_nm:1550,basis:'TE0',sections,side});
const part = (kappa_m_inv,detuning_rad_m=0,length_nm=1e6) =>
  ({length_nm,detuning_rad_m,kappa_m_inv});
function near(x,y,tol=2e-12) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected scattering diagnostic');
}

const stop = solve([part(1000)]);
near(stop.R,Math.tanh(1)**2);
near(stop.T,1/Math.cosh(1)**2);
near(stop.r_phase_rad,Math.PI/2);
const long = solve([part(1e6)]);
near(long.R,1);
near(long.T,0);
check(long.t_phase_rad===null);
const empty = solve([part(0,-1234)]);
near(empty.t_phase_rad,-1.234);
near(empty.T,1);
check(empty.r_phase_rad===null);
near(solve([part(1234,555,0)]).T,1);
for (const sign of [1,-1]) {
  const edge = solve([part(1000,sign*1000)]);
  near(edge.t[0],0.5);
  near(edge.t[1],sign*0.5);
  near(edge.r[0],-sign*0.5);
  near(edge.r[1],0.5);
  for (const delta of [1e-10,-1e-10]) {
    near(solve([part(1000,sign*1000+delta)]).T,0.5);
  }
}
near(solve([part(1000),part(-1000)]).T,1);
near(solve([part([0,1000])],'right').r[0],-Math.tanh(1));

// Integrate the complex envelope equations in real coordinates using
// independent RK4 steps. Reconstruct both boundary conditions.
const stack = [part([700,400],1250),part([-810,555],-320,750000),part([0,900],200,350000)];
for (const side of ['left','right']) {
  const result = solve(stack,side);
  check(result.reciprocal && result.unitary);
  near(result.balance_error,0);
  let state = side==='left' ? [1,0,...result.r] : [0,0,...result.t];
  for (const {length_nm,detuning_rad_m:d,kappa_m_inv:[a,b]} of stack) {
    const h = length_nm*1e-9/300;
    const slope = ([u,v,x,y]) => [-d*v-a*y-b*x,d*u+a*x-b*y,a*v-b*u+d*y,-a*u-b*v-d*x];
    const step = (k,f) => state.map((x,j) => x+h*f*k[j]);
    for (let i=0;i<300;i++) {
      const k1 = slope(state);
      const k2 = slope(step(k1,0.5));
      const k3 = slope(step(k2,0.5));
      const k4 = slope(step(k3,1));
      state = state.map((x,j) => x+h*(k1[j]+2*k2[j]+2*k3[j]+k4[j])/6);
    }
  }
  const expected = side==='left' ? [...result.t,0,0] : [...result.r,1,0];
  state.forEach((x,j) => near(x,expected[j],1e-11));
}
for (const sections of [[],[part(1,2,-1)],[part([1,2,3])],[part(1000,[1,2])],
                        [{...part(1000),alpha_power_m_inv:1}],[part(1e6),part(-1e6)]]) {
  let failed = false;
  try { solve(sections); } catch(e) { failed = e instanceof RangeError; }
  check(failed);
}
