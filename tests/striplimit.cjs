"use strict";
const run=require("../os_photonics/striplimit.cjs");
const sample={"task":"striplimit","wavelength_nm":532,"substrate_n":1.5,"thickness_nm":60,"width_nm":180,"depth_cells":3,"tm_cell":"square"};
const calc=change=>run({...sample,depth_cells:undefined,...change});
function check(ok) {if (!ok) throw Error("striplimit check failed")}
function near(a,b,tol=1e-8) { if (!(Math.abs(a-b)<=tol)) throw Error(a+" vs "+b) }
const base=run(sample);
check(base.status==="computed"&&base.plane.spectral_error<1e-9);
near(base.width_error,.093538681);
near(base.grid.mesh_error,.001038174);
for (const i of [0,1])
  near(base.grid.mesh_bias[i]+base.width_bias[i],base.grid.total_bias[i],1e-13);
const one=calc({depth_cells:1});
check(one.grid.mesh_error>9*base.grid.mesh_error);
const broad=calc({width_nm:6480});
check(broad.width_error<.002&&broad.plane.spectral_error<1e-9);
check(calc({atol:1e-12}).status==="unresolved");
let bad=false;
try {calc({depth_cells:2})} catch {bad=true}
check(bad);

// Independent homogeneous-host real-space evaluation. Integrate the
// x derivative in (1+∂xx)G by parts to the two vertical edges. Split
// the quarter rectangle into triangles, putting the log at u=0.
const homogeneous=calc({substrate_n:1});
const a=Math.PI*180/532,b=Math.PI*60/532;
function G(r) {
  let J=0,Y=0,h=0,f=1;
  for (let i=0;i<16;i++) {
    J+=f; Y+=f*(Math.log(r/2)+.5772156649015329-h);
    h+=1/(i+1);
    f*=-r*r/(4*(i+1)**2);
  }
  return [-Y/(2*Math.PI),J/4];
}
const sum=[0,0];
function add(factor,vector) {for (const i of [0,1]) sum[i]+=factor*vector[i]}
const N=240,eps=1e-5;
for (let j=0;j<N;j++) {
  const u=(j+.5)/N,y=b*u,w=4*b*Math.cos(y)/N;
  add(w/(2*eps),G(Math.hypot(a+eps,y)));
  add(-w/(2*eps),G(Math.hypot(a-eps,y)));
  for (let i=0;i<N;i++) {
    const v=(i+.5)/N,J=4*a*b*u/(N*N);
    add(J*Math.cos(y*v),G(Math.hypot(a*u,y*v)));
    add(J*Math.cos(y),G(Math.hypot(a*u*v,y)));
  }
}
const [re,im]=homogeneous.strip.slope;
near(re*Math.cos(b)-im*Math.sin(b),sum[0],5e-6);
near(im*Math.cos(b)+re*Math.sin(b),sum[1],5e-6);
