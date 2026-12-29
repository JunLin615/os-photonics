"use strict";
const run=require("../os_photonics/open2d.cjs");
const cylinder=require("../os_photonics/cylinder.cjs");
function check(value) { if (!value) throw Error("disk check failed"); }

// Independent interior loss quadrature for the synthetic cylinder below.
// Reconstruct each interior harmonic from its boundary value J_m + a_m H_m.
// Use only for this small size parameter, away from interior Bessel zeros.
function quadrantLoss(reference,tm,nk,radial=24,angular=16) {
  const x=reference.size_parameter;
  const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
  const add=([a,b],[c,d])=>[a+c,b+d];
  const sq=([a,b])=>a*a+b*b;
  const scale=([a,b],v)=>[a*v,b*v];
  const div=(a,b)=>scale(mul(a,[b[0],-b[1]]),1/sq(b));
  const y=scale(nk,x);
  const J=(m,z)=>{
    let term=[1,0], value=[0,0], derivative=[0,0];
    for (let j=1;j<=m;j++) term=scale(mul(term,z),1/(2*j));
    for (let j=0;j<15;j++) {
      value=add(value,term);
      derivative=add(derivative,scale(term,m+2*j));
      term=scale(mul(term,mul(z,z)),-1/(4*(j+1)*(m+j+1)));
    }
    return {value,derivative};
  };
  let y0=0,y1=0,t=1,h=0;
  for (let j=0;j<15;j++) {
    const v=Math.log(x/2)+0.5772156649015329-h;
    y0+=2/Math.PI*t*v;
    y1-=2/(Math.PI*x)*t*(1+2*j*v);
    t*=-x*x/(4*(j+1)**2);
    h+=1/(j+1);
  }
  const Y=[y0,y1];
  const modes=reference.orders.slice(0,10).map(({m,a})=>{
    if (m>=2) Y.push(2*(m-1)*Y[m-1]/x-Y[m-2]);
    const j=J(m,[x,0]).value;
    const boundary=add(j,mul(a,[j[0],Y[m]]));
    const phase=[ [1,0],[0,1],[-1,0],[0,-1] ][m%4];
    return scale(mul(phase,div(boundary,J(m,y).value)),m?2:1);
  });
  const totals=[0,0,0,0];
  for (let l=0;l<radial;l++) {
    const r=(l+.5)/radial;
    const waves=modes.map((b,m)=>{
      const {value,derivative}=J(m,scale(y,r));
      return [mul(b,value),mul(b,derivative)];
    });
    for (let s=0;s<4*angular;s++) {
      const phi=(s+.5)*Math.PI/(2*angular);
      const angle=phi-reference.angle_deg*Math.PI/180;
      let u=[0,0],dr=[0,0],da=[0,0];
      waves.forEach(([v,d],m)=>{
        u=add(u,scale(v,Math.cos(m*angle)));
        dr=add(dr,scale(d,Math.cos(m*angle)));
        da=add(da,scale(v,-m*Math.sin(m*angle)));
      });
      const q=(Math.cos(phi)>0?2:0)+(Math.sin(phi)>0?1:0);
      const density=tm?(sq(dr)+sq(da))/(sq(nk)**2*x*x*r*r):sq(u);
      totals[q]+=r*density;
    }
  }
  // K Im(epsilon) times the cross-sectional field integral in air.
  const factor=x*80*2*nk[0]*nk[1]*Math.PI/(2*angular*radial);
  return totals.map(v=>v*factor);
}

function trial(pol,loss,n=4,real=1.5) {
  const nk=[real,loss];
  const base={polarization:pol,angle_deg:21,directions:64,wavelength_nm:600};
  const exact=cylinder({...base,n:nk,radius_nm:80});
  const request={...base,disk:{shape_zx:[n,n],radius_nm:80,n:nk},pitch_nm:160/n,
    pml_cells:2*n,padding_cells:n,
    absorption:{source:"synthetic",center_m:[0,0,0],length_y_m:.001,incident_W_m2:1000}};
  const axis=Array.from({length:n},(_,i)=>2*i+1-n);
  const indices=axis.map(z=>axis.map(x=>x*x+z*z<=n*n?nk:1));
  const count=indices.flat().filter(v=>v===nk).length;
  const ref=loss?quadrantLoss(exact,pol==="TM",nk):null;
  if (ref) {
    const dense=quadrantLoss(exact,pol==="TM",nk,48,32);
    check(ref.reduce((s,v,i)=>s+Math.abs(v-dense[i]),0)<0.001*exact.absorption_nm);
    check(Math.abs(dense.reduce((s,v)=>s+v,0)-exact.absorption_nm)<0.0001*exact.absorption_nm);
  }
  function metrics(r) {
    if (r.status!=="converged") throw Error(r.status);
    check(Math.abs(r.flux_balance_error_nm)<1e-6);
    let complex=0;
    for (const [i,{F}] of exact.far_field.entries()) {
      const [a,b]=r.far_field[i].F;
      complex=Math.max(complex,Math.hypot(a-F[0],b-F[1]));
    }
    const [u,v]=exact.far_field[0].F;
    const [a,b]=r.far_field[0].F;
    const phase=Math.atan2(b*u-a*v,a*u+b*v);
    const Q=[0,0,0,0];
    r.absorption.power_W.forEach((w,i)=>{Q[(i%n>=n/2?1:0)+(i>=n*n/2?2:0)]+=w*1e9;});
    const spatial=loss?Q.reduce((s,q,i)=>s+Math.abs(q-ref[i]),0)/exact.absorption_nm:0;
    return {complex,phase,spatial,Q,scattering:r.scattering_nm/exact.scattering_nm-1,
      absorption:loss?r.absorption_nm/exact.absorption_nm-1:r.absorption_nm,
      cellError:r.absorption.cell_l1_error_W,areaError:r.disk?.area_error_nm2};
  }
  const stair=metrics(run({...request,disk:undefined,indices,pitch_nm:80*Math.sqrt(Math.PI/count)}));
  const smooth=metrics(run(request));
  return {stair,smooth,ref,abs:exact.absorption_nm};
}

for (const pol of ["TE","TM"]) for (const loss of [0,.04]) {
  const {smooth,stair}=trial(pol,loss);
  check(smooth.complex<.051 && smooth.complex<stair.complex);
  check(Math.abs(smooth.phase)<.007 && Math.abs(smooth.phase)<Math.abs(stair.phase));
  check(Math.abs(smooth.scattering)<.01 && Math.abs(smooth.scattering)<Math.abs(stair.scattering));
  check(Math.abs(smooth.areaError)<1e-9 && smooth.cellError<1e-20);
  if (loss) {
    check(smooth.spatial<.045 && smooth.spatial<stair.spatial);
    check(Math.abs(smooth.absorption)<.025 && Math.abs(smooth.absorption)<Math.abs(stair.absorption));
  } else check(smooth.absorption===0 && smooth.Q.every(v=>v===0));
}

// A translated, entirely subcell disk conserves area. No power is assigned
// to cells outside it. The single circular inclusion must fit in the mesh.
const disk={shape_zx:[2,3],radius_nm:5,n:[1.25,.01],center_xz_nm:[35,-15]};
const sample={disk,polarization:"TM",pitch_nm:30,wavelength_nm:600,padding_cells:4,pml_cells:8};
const result=run(sample);
check(result.status==="converged" && Math.abs(result.disk.area_error_nm2)<1e-10);
check(result.cell_absorption_nm.flat().every((w,i)=>i===2 ? w>0 : w===0));
for (const change of [{indices:[[1]]},{disk:{...disk,radius_nm:20}},
                      {disk:{...disk,n:[.2,1]}},{disk:{...disk,shape_zx:[0,2]}}]) {
  let rejected=false;
  try { run({...sample,...change}); } catch { rejected=true; }
  check(rejected);
}

// Run this file with --table to print the optional finer-grid comparison.
if (typeof process!=="undefined" && process.argv.includes("--table")) {
  for (const pol of ["TE","TM"]) for (const [n,loss] of [[4,0],[4,.04],[8,.04]])
    console.log(JSON.stringify({pol,n,loss,...trial(pol,loss,n)}));
  console.log(JSON.stringify({weak_TM:trial("TM",.01,4,1.1)}));
}
