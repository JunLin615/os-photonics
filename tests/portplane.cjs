'use strict';
const portplane=require('../os_photonics/portplane.cjs');
const z=[0,0],o=[1,0],p=t=>[Math.cos(t),Math.sin(t)];
const row=(w,b,t)=>({wavelength_nm:w,beta_rad_m:b,
  reference_S:[[z,o],[o,z]],target_S:[[z,t],[t,z]]});
const input={channels:['L','R'],source:'synthetic through',propagation_source:'synthetic leads',
  reference_planes_nm:[0,1000],outward_sign:[-1,1],target_bounds_nm:[[-1400,0],[1000,1400]],
  fit:[row(1000,[2e6*Math.PI,2e6*Math.PI],p(.6*Math.PI)),
       row(500,[4e6*Math.PI,4e6*Math.PI],p(1.2*Math.PI))],
  holdout:[row(800,[2.5e6*Math.PI,5e6*Math.PI],[-1,0])]};
const result=portplane(input);
const check=x=>{if(!x)throw Error('portplane check failed');};
const near=(x,y,t=1e-5)=>check(Math.abs(x-y)<t);
const {fit,validated}=result;
check(fit.status==='compatible'&&fit.regions.length===2);
for(const [j,r] of fit.regions.entries()) {
  for(const [x,y] of r.vertices_nm) near(y-1000-x,[300,1300][j]);
  check(r.bounds_nm[0][1]-r.bounds_nm[0][0]>290);
}
check(validated.status==='compatible'&&validated.regions.length===1);
const v=validated.regions[0];
check(v.fit_index===0&&v.max_residual<1e-8);
near(v.witness_nm[0],-200);
near(v.witness_nm[1],1100);
const wrong=portplane({...input,target_bounds_nm:[[-1100,-1100],[1200,1200]]});
check(wrong.fit.status==='compatible'&&wrong.validated.reason==='phase');

// An inward 125 nm move gives a reflected phase -pi/2 at 1000 nm.
// No observation of port R means even the holdout-free fit must
// leave its whole prior intact. 0.1 complex error permits
// a half-width of 2 asin(0.05) / (2 beta).
const mirror=(w,t)=>({wavelength_nm:w,beta_rad_m:[2e9*Math.PI/w,3e9*Math.PI/w],
  reference_S:[[o,z],[z,z]],target_S:[[t,z],[z,z]],absolute_error:0.1});
const a=mirror(1000,[0,-1]),b=mirror(2000,p(-Math.PI/4));
const request={...input,target_bounds_nm:[[0,250],[0,3000]],fit:[a,b],holdout:[]};
const r=portplane(request);
check(r.validated===null&&r.fit.regions.length===1);
const [[l,h],[y0,y1]]=r.fit.regions[0].bounds_nm;
near(l,125-1000*Math.asin(.05)/(2*Math.PI));
near(h,250-l);
near(y0,0);near(y1,3000);
check(portplane({...request,fit:[a,{...b,target_S:[[z,z],[z,z]]}]}).fit.reason==='magnitude');
const q=portplane({...input,max_regions:1});
check(q.fit.reason==='region_limit'&&q.fit.regions===null&&q.validated===null);
for(const bad of [{holdout:[input.fit[0]]},{outward_sign:[-1,0]},{fit:[a,b],holdout:[{...a,wavelength_nm:2,beta_rad_m:[0,0]}]},
  {target_bounds_nm:[[4,2],[0,0]]},{fit:[{...a,absolute_error:-1},b]}]) {
  let failed=false;
  try {portplane({...input,...bad});} catch {failed=true;}
  check(failed);
}
