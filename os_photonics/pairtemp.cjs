"use strict";
const dimer=require("./dimer.cjs");

// Surface and volume means need only the azimuthal average. Expand the
// exterior field of each equal sphere about its own center, +z for both.
function means(spheres,R,gap,k0,ks,L) {
  const ratio=R/(2*R+gap), rho=ratio/(1-ratio);
  if (!(rho<1)) throw Error("indistinguishable centers at this precision");
  const K=1e9/(4*Math.PI*R*k0);
  const modes=Array.from({length:L+1},(_,i)=>i);
  const moments=spheres.map(({rings},i)=>{
    const p=modes.map(()=>0);
    let internal=0;
    for(const r of rings) {
      const x=r.radius_nm/R,w=r.power_W*K;
      internal+=.5*w*(k0/ks[i])*(1-x*x);
      let old=0,current=1;
      for(const n of modes) {
        p[n]+=w*current;
        [old,current]=[current,((2*n+1)*r.mu*x*current-n*x*x*old)/(n+1)];
      }
    }
    const source=p.map((v,n)=>v*(2*n+1)/(n+1+n*ks[i]/k0));
    const reflect=modes.map(n=>n*(1-ks[i]/k0)/(n+1+n*ks[i]/k0));
    return {internal,source,reflect};
  });
  // Translation from the upper center has (-1)^n, from below (-1)^l.
  const matrix=modes.map(l=>{
    let v=ratio**(l+1);
    return modes.map(n=>{const t=v;v*=ratio*(l+n+1)/(n+1);return t;});
  });
  function incident(y,i,l) {
    return matrix[l].reduce((sum,t,n)=>sum+t*y[1-i][n]*((i?l:n)%2?-1:1),0);
  }
  let y=moments.map(m=>m.source);
  const scale=Math.max(...y.map(v=>v[0]));
  let residual=0,iterations=0;
  for(;;) {
    const next=moments.map(({source,reflect},i)=>
      modes.map(l=>source[l]+reflect[l]*incident(y,i,l)));
    residual=Math.max(...next.flatMap((v,i)=>v.map((s,l)=>Math.abs(s-y[i][l]))));
    iterations++;
    if(residual<=1e-13*scale || iterations>=160)break;
    y=next;
  }
  const tail=Math.max(...matrix.map((row,l)=>
    Math.max(0,rho**(l+1)-row.reduce((a,b)=>a+b,0))))+1e-14;
  // |P_l| <= 1 and the infinity norm of translation is rho.
  const maxMoment=2*scale/(1-rho);
  const error=(residual+tail*maxMoment)/(1-rho);
  const means=moments.map(({internal,source},i)=>{
    const mutual=incident(y,i,0);
    return {surface_K:source[0]+mutual,volume_K:source[0]+mutual+internal,
      incident_K:mutual,isolated_volume_K:source[0]+internal,
      other_monopole_K:ratio*moments[1-i].source[0]};
  });
  return {means,iterations,residual_K:residual,thermal_bound_K:error,
          contraction:rho,order:L};
}

module.exports=function pairtemp(q) {
  const {device,host_W_mK:k0,spheres_W_mK:ks,order:L=32,atol_K:tol}=q;
  if(!Array.isArray(ks)||ks.length!==2||![k0,...ks,tol].every(x=>Number.isFinite(x)&&x>0)
      || !Number.isInteger(L)||L<2||L>64||!device?.heat)
    throw Error("expected positive conductivities, atol_K, order 2..64 and dimer heat");
  const {heat}=dimer(device);
  const result=means(heat.spheres,device.radius_nm,device.gap_nm,k0,ks,L);
  if(![result.thermal_bound_K,...result.means.flatMap(Object.values)].every(Number.isFinite))
    throw Error("nonfinite thermal response");
  return {...result,status:heat.status==="computed"&&result.thermal_bound_K<=tol?"computed":"unresolved",
    heat_status:heat.status,heat_metric:heat.metric,powers_W:heat.spheres.map(s=>s.power_W)};
};
module.exports.means=means;
