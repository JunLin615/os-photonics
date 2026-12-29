"use strict";
const run=require("../os_photonics/shellimage.cjs");
const example={"task":"shellimage","source":"synthetic","sphere":{"wavelength_nm":532,"radius_nm":60,"core_radius_nm":32,"core_n":[1.7,0.03],"shell_n":[1.3,0.01],"diameter_cells":3},"na":0.8,"magnification":20,"irradiance_W_m2":1000000,"x_m":[-0.000001,0,0.000001],"y_m":[-0.000001,0,0.000001],"detector":{"shape":[1,1],"center_m":[0,0],"pitch_m":[0.000002,0.000002]}};
const sphere={...example.sphere,diameter_cells:undefined};
const base={...example,sphere};
function check(x) { if (!x) throw Error("shellimage check failed") }
function near(a,b,tol=1e-10) {if (!(Math.abs(a-b)<=tol)) throw Error(a+" vs "+b)}
const r=run(example);
near(r.collected_nm2,104.83305931,1e-6);
near(r.detector.active_W/1e-12,6.94069736,1e-6);
check(r.voxel_difference.max_field_sqrt_W_per_m<.04);
near(r.voxel_difference.covered_active_W/1e-12,-.37642753,1e-6);
check(r.diagnostics.polar_change.pixel_l1_W<1e-18);
check(r.detector.diagnostics.coarsening.pixel_l1_W>3e-13);

// Direct angular sum on one diagonal image point, avoiding Bessel functions.
// Rotate the parallel and perpendicular fields before projecting on x,y.
const k=2*Math.PI/532, scale=1e3/(20*532);
const direct=[[0,0],[0,0]];
const n=r.intervals,m=48,height=1-Math.sqrt(.6);
for (let i=0;i<=n;i++) {
  const {angle_deg,S1,S2}=r.optical.angular[i];
  const theta=angle_deg*Math.PI/180, c=Math.cos(theta);
  const w=2*c*height/(3*n)*(!i||i===n?1:i%2?4:2)*2*Math.PI/m;
  for (let j=0;j<m;j++) {
    const a=Math.cos(2*Math.PI*j/m),b=Math.sin(2*Math.PI*j/m);
    const phase=-k*1000/20*Math.sin(theta)*(a+b);
    const C=w*scale*Math.cos(phase)/k,S=w*scale*Math.sin(phase)/k;
    const X=S2.map((v,l)=>a*a*v+b*b*S1[l]);
    const Y=S2.map((v,l)=>a*b*(v-S1[l]));
    for (const [l,[u,v]] of [X,Y].entries()) {
      direct[l][0]+=-v*C-u*S;
      direct[l][1]+=u*C-v*S;
    }
  }
}
for (const i of [0,1]) for (const j of [0,1])
  near(r.field_sqrt_W_per_m[2][2][i][j],direct[i][j]);

const cross=run({...base,analyzer:[[0,0],[1,0]]});
near(cross.selected_nm2,r.y_nm2);
near(cross.irradiance_W_m2[1][1],0);
check(cross.irradiance_W_m2[2][2]>0);
const round=run({...base,analyzer:[[Math.SQRT1_2,0],[0,Math.SQRT1_2]]});
near(round.selected_W/r.collected_W,.5);
const dipole=run({...base,sphere:{...sphere,radius_nm:.2,core_radius_nm:.1}});
near(dipole.collected_nm2/dipole.optical.scattering_nm2,(4-3*.6-.6**3)/8,1e-6);
near(dipole.y_nm2/dipole.optical.scattering_nm2,(1-.6)**3/32,1e-7);
const skipped=run({...example,sphere:{...example.sphere,max_cells:1}});
check(skipped.grid.status==="unresolved"&&!skipped.voxel_difference);
check(run({...base,sphere:{...sphere,max_order:1}}).status==="source_unresolved");
check(run({...base,detector:{...base.detector,center_m:[1e-6,0]}}).detector.active_W===null);
const denser=Array.from({length:9},(_,i)=>(i-4)*.25e-6);
const dense=run({...base,x_m:denser,y_m:denser});
near(dense.detector.active_W/1e-12,7.06088507,1e-6);
check(dense.detector.diagnostics.coarsening.pixel_l1_W<3e-14);
for (const change of [{na:1.1},{intervals:5},{x_m:[0,1e-4]},{analyzer:[[1,1],[0,0]]}]) {
  let bad=false;
  try {run({...base,...change})} catch {bad=true}
  check(bad);
}
const empty=run({...base,sphere:{...sphere,core_n:1,shell_n:1}});
check(empty.status==="dark"&&empty.detector.active_W===0);
