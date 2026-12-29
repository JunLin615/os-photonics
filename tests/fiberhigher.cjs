'use strict';
const fiberhigher=require('../os_photonics/fiberhigher.cjs');
const fiberhe=require('../os_photonics/fiberhe.cjs');
const fiberport=require('../os_photonics/fiberport.cjs');
function check(ok) { if (!ok) throw Error('unexpected higher-mode result'); }
function near(x,y,tol) { if (!(Math.abs(x-y)<tol)) throw Error(x+' vs '+y); }
const p={wavelength_nm:1550,radius_nm:500,n_core:1.8,n_clad:1};
const above=fiberhigher(p);
const at=V=>({...p,radius_nm:p.radius_nm*V/above.V});
const j=above.cutoff_V;
check(!above.single_mode&&!fiberhe(p).below_first_higher_cutoff);
check(fiberhigher(at(j-1e-8)).single_mode&&fiberhe(at(j-1e-8)).below_first_higher_cutoff);
const edge=fiberhigher(at(j));
check(edge.single_mode===null&&edge.status==='cutoff_band'&&!edge.modes.length);

// Independent radial shooting in x=log(r/a). For the order-one
// transverse amplitude G, y=d(log G)/dx solves y'=1-q exp(2x)-y².
// Start with regular and decaying end conditions, integrate to x=0.
function shoot(q,start,y) {
  const steps=8192,h=-start/steps;
  const f=(x,y)=>1-q*Math.exp(2*x)-y*y;
  for (let i=0;i<steps;i++) {
    const x=start+i*h;
    const a=f(x,y),b=f(x+h/2,y+h*a/2),c=f(x+h/2,y+h*b/2),d=f(x+h,y+h*c);
    y+=h*(a+2*b+2*c+d)/6;
  }
  return y+1;
}
for (const V of [2.41,3.1,4.95]) {
  const {modes}=fiberhigher(at(V));
  check(modes[0].n_eff>modes[1].n_eff && modes[1].n_eff>1);
  for (const {name,u,w} of modes) {
    const P=shoot(u*u,-14,1),Q=shoot(-w*w,Math.log(30/w),-30.5);
    near(P/(name==='TM01'?p.n_core**2:1),Q,1e-8);
  }
}

// As w tends to zero K0 ~ log(2/w)-gamma, K1 ~ 1/w.
const weaklyBound=fiberhigher(at(j+1e-8));
for (const {name,w,core_power_fraction,index_gap} of weaklyBound.modes) {
  const A=name==='TM01'?p.n_core**2:1;
  const D=weaklyBound.margin_V*(weaklyBound.V+j);
  near(w*w*(1+2*A*(Math.log(2/w)-0.5772156649015329))/D,1,1e-7);
  check(core_power_fraction<0.05&&index_gap>0);
}
const weak=fiberhigher({...p,n_core:1.000001,radius_nm:3*1550/(2*Math.PI*Math.sqrt(0.000002000001))});
near(weak.modes[0].b,weak.modes[1].b,1e-6);

// Integrate signed axial flux on a log-spaced cladding and test
// orthogonality to both HE11 polarizations on the actual fiber port.
const points_nm=[],weights=[];
const N=256;
for (const outer of [false,true]) for (let i=0;i<=N;i++) {
  const t=i/N,r=outer?Math.exp(4*t):t,dr=outer?4*r:1;
  const weight=(i===0||i===N?1:i%2?4:2)*r*dr/(3*N);
  if (!weight) continue;
  for (let j=0;j<8;j++) {
    const phi=j*Math.PI/4;
    const R=p.radius_nm*(outer&&i===0?1+1e-12:!outer&&i===N?1-1e-12:r);
    points_nm.push([R*Math.cos(phi),R*Math.sin(phi)]);
    weights.push(2*Math.PI*p.radius_nm**2*weight/8);
  }
}
for (const mode of fiberhigher({...p,points_nm}).modes) {
  const samples=mode.fields.map((f,i)=>({...f,weight_nm2:weights[i]}));
  const trace=fiberport({...p,source:'synthetic '+mode.name,samples});
  near(trace.input_net_W,1,2e-7);
  near(trace.forward_W+trace.backward_W,0,1e-24);
  near(trace.unassigned_net_W,1,2e-7);
  const core=fiberport({...p,source:'core only',samples:samples.slice(0,N*8)});
  near(core.input_net_W,mode.core_power_fraction,2e-7);
}
// At the positive x-axis the normal displacement and all tangential
// fields are continuous. Curl equations fix the longitudinal signs.
const h=1e-3;
const probes=[500-h,500+h,250-h,250+h,250].map(x=>[x,0]);
for (const {fields,name} of fiberhigher({...p,points_nm:probes}).modes) {
  for (const key of ['E_V_m','H_A_m']) for (let i=0;i<3;i++) {
    const scale=key==='E_V_m'&&i===0?p.n_core**2:1;
    const left=fields[0][key][i][i===2?1:0]*scale,right=fields[1][key][i][i===2?1:0];
    if (right) near(left/right,1,3e-5);
    else near(left,0,1e-8);
  }
  const tm=name==='TM01',key=tm?'H_A_m':'E_V_m';
  const curl=(fields[3][key][1][0]-fields[2][key][1][0])/(2*h)+fields[4][key][1][0]/250;
  const rhs=tm?p.n_core**2*fields[4].E_V_m[2][1]/376.730313668:
    -376.730313668*fields[4].H_A_m[2][1];
  near(curl/(2*Math.PI/1550*rhs),1,1e-8);
}
for (const bad of [{n_core:[1.8,0.1]},{radius_nm:0},{radius_nm:5000},{points_nm:[[1]]}]) {
  let failed=false;
  try {fiberhigher({...p,...bad});} catch {failed=true;}
  check(failed);
}
