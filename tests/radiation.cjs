'use strict';

const radiation = require('../os_photonics/radiation.cjs');
const modes = require('../os_photonics/modes.cjs');
function near(x,y,tol=1e-11) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected radiation diagnostic');
}

const base = {wavelength_nm:1000,n_core:1.6,n_clad:1.45,thickness_nm:800,
  exit_n:1,window_widths_nm:[6000,12000,24000]};
// Independent spatial integration of the real Ey samples. In units of
// half-thickness, cover ±100 with midpoint cells, including slow odd tails.
const dt = 0.01;
const x_nm = Array.from({length:20000},(_,j) => (j+0.5-10000)*dt*400);
const fields = modes({...base,polarization:'TE',x_nm}).modes;
for (const order of [0,1]) {
  const r = radiation({...base,order});
  const e = fields[order].fields.E_V_m.map(z => z[0]);
  const area = dt*e.reduce((s,x) => s+x*x,0);
  for (const {p,F} of r.angular) {
    const ft = e.reduce((sum,x,j) => sum+x*(order ?
      -Math.sin(p*x_nm[j]/400) : Math.cos(p*x_nm[j]/400)),0);
    near(F[order],ft*dt/Math.sqrt(2*Math.PI*area),2e-6);
    near(F[1-order],0);
  }
  check(r.reactive_var_m<0 && r.radiated_W_m>0);
  check(Math.abs(r.parseval_error)<r.tail_bounds.norm+r.quadrature_delta.evanescent_norm);
  const more = radiation({...base,order,p_max:128,panels:1024});
  check(Math.abs(r.reactive_var_m-more.reactive_var_m)<r.tail_bounds.reactive_var_m);
  const [small,,large] = r.windows;
  check(Math.abs(large.radiated_delta_W_m)<Math.abs(small.radiated_delta_W_m)/5);
  check(small.outside_norm>large.outside_norm && small.omitted_norm>=0);

  // Project the clipped field onto Dirichlet harmonics by direct quadrature.
  const f = order ? Math.sin : Math.cos;
  const B = 6000/800;
  let flux = 0;
  for (let j=0;j<small.propagating_terms;j++) {
    const p = (j+(order ? 1 : 0.5))*Math.PI/B;
    const a = e.reduce((s,x,i) => Math.abs(x_nm[i])<3000 ? s+x*f(p*x_nm[i]/400) : s,0);
    flux += (dt*a)**2/(B*area)*Math.sqrt(1-(p/r.light_line_p)**2)/r.n_eff;
  }
  near(small.radiated_W_m,flux,2e-6);
  const angles_deg = Array.from({length:360},(_,j) => -90+(j+0.5)/2);
  const dense = radiation({...base,order,angles_deg}).angular;
  near(dense.reduce((s,x) => s+x.normalized_per_rad,0)*Math.PI/360,1,1e-10);
}
check(radiation({...base,exit_n:2}).radiated_W_m>1);
for (const options of [{order:2},{polarization:'TM'},{p_max:1},{window_widths_nm:[700]}]) {
  let failed = false;
  try { radiation({...base,...options}); } catch(e) { failed = e instanceof RangeError; }
  check(failed);
}
