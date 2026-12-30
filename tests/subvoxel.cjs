"use strict";
const solve=require("../os_photonics/subvoxel.cjs");
const exact=require("../os_photonics/submie.cjs");
const point=require("../os_photonics/interfacebody.cjs");
const sample={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"sphere":{"center_nm":[0,0,90],"radius_nm":60,"diameter_cells":3,"n":[1.5,0.02]}};
const {sphere,...common}=sample;
function check(x){if(!x) throw Error("subvoxel check failed")}
function near(x,y,t=1e-8){if(!(Math.abs(x-y)<=t)) throw Error(x+" vs "+y)}

// Match volume polarizability, including radiation reaction. The point
// reference uses the incoming phase at the center, our phase is at z=0.
const single={...common,pitch_nm:20,origin_nm:[0,0,32],feedback_rtol:1e-10,
  cells:[{ijk:[0,0,0],n:sphere.n}]};
const R=20*Math.cbrt(3/(4*Math.PI));
const ref=point({...common,semiaxes_nm:[R,R,R],n:sphere.n,height_nm:32,polarization:"p"});
const one=solve(single);
check(one.status==="computed");
for(const key of ["scattering_nm2","upper_nm2","supercritical_nm2","absorption_nm2"])
  near(one[key],ref[key]);
const [x,y]=ref.moment_nm3[0],a=2*Math.PI*32/532;
near(one.moments[0].moment_nm3[0][0],x*Math.cos(a)+y*Math.sin(a));
near(one.moments[0].moment_nm3[0][1],y*Math.cos(a)-x*Math.sin(a));

// Noncoplanar dielectric pair with mixed xz interactions. Rotating the
// sites by 90 degrees along with the incident polarization preserves power.
const pair={...single,cells:[...single.cells,{ijk:[2,1,1],n:1.7}]};
const v=solve(pair),rot=solve({...pair,polarization:"y",
  cells:[...single.cells,{ijk:[-1,2,1],n:1.7}]});
check(v.status==="computed"&&rot.status==="computed");
near(v.balance_error_nm2,0);
near(v.scattering_nm2,rot.scattering_nm2);
near(v.moments[0].moment_nm3[2][0],rot.moments[0].moment_nm3[2][0]);
check(solve({...pair,max_iterations:0}).status==="inner_unresolved");
check(solve({...pair,feedback_steps:0}).status==="feedback_unresolved");
check(solve({...pair,panels:1,quadrature_rtol:1e-9}).status==="quadrature_unresolved");
check(solve({...common,sphere:{...sphere,diameter_cells:5}}).status==="over_budget");

// Five small grids. Keep the center fixed for the equal-volume sensitivity.
const reference=radius_nm=>exact({...common,radius_nm,height_nm:90,n:sphere.n});
const pupil={"inner_na":1.1,"na":1.4,"stokes":[1,1,0,0],"analyzer":[-1,0,0]};
const target=exact({...common,radius_nm:60,height_nm:90,n:sphere.n,collection:pupil});
check(target.collection.status==="computed");
check(target.status==="computed");
function raster(d) {
  const cells=[],pitch_nm=120/d,o=(1-d)*pitch_nm/2;
  for(let x=0;x<d;x++) for(let y=0;y<d;y++) for(let z=0;z<d;z++)
    if(Math.hypot(2*x+1-d,2*y+1-d,2*z+1-d)<=d)
      cells.push({ijk:[x,y,z],n:sphere.n});
  return solve({...common,cells,pitch_nm,origin_nm:[o,o,90+o]});
}
const results=[];
for(const d of [2,3,4]) {
  const r=solve({...sample,collection:pupil,sphere:{...sphere,diameter_cells:d}});
  check(r.status==="computed");
  near(r.absorption_nm2,r.sphere.integrated_absorption_nm2);
  near(r.sphere.occupied_nm3,4*Math.PI*60**3/3);
  const bias=r.scattering_nm2-target.scattering_nm2;
  near(bias,[-6.952746,-2.742901,-1.674075][d-2],1e-5);
  const row={d,bias,absorption_bias:r.absorption_nm2-target.absorption_nm2};
  check(r.collection.status==="computed");
  row.annulus_bias=r.collection.collected_nm2-target.collection.collected_nm2;
  row.crossed_bias=r.collection.selected_nm2-target.collection.selected_nm2;
  near(row.annulus_bias,[-.506950,-.389614,-.264936][d-2],1e-5);
  near(row.crossed_bias,[.435565,.226136,.144285][d-2],1e-5);
  if(d!==2) {
    const grid=raster(d),matched=reference(Math.cbrt(3*grid.diagnostics.volume_nm3/(4*Math.PI)));
    check(grid.status==="computed"&&matched.status==="computed");
    row.volume_shift=matched.scattering_nm2-target.scattering_nm2;
    row.remainder=grid.scattering_nm2-matched.scattering_nm2;
    near(row.remainder,[-15.138289,-1.759538][d-3],1e-5);
  }
  results.push(row);
}
if(require.main===module) console.log(JSON.stringify(results));

// Azimuth asymmetry: rotate both sites, analyzer frame and incident field.
// A lab rotation by 90 degrees negates Q,U but preserves I,V.
const asym={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,80],"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[8,2,1],"n":1.7}],"collection":{"inner_na":1.1,"na":1.4,"analyzer":[0,0,1],"span_deg":60,"azimuth_deg":0}};
const sector=(azimuth_deg,span_deg=60,azimuth_nodes=12)=>solve({...asym,azimuth_nodes,
  collection:{...asym.collection,azimuth_deg,span_deg}}).collection;
const first=sector(0),turned=solve({...asym,polarization:"y",
  cells:[single.cells[0],{ijk:[-2,8,1],n:1.7}],
  collection:{...asym.collection,azimuth_deg:90}}).collection;
check(first.status==="computed"&&turned.status==="computed");
first.stokes_nm2.forEach((s,i)=>near(s,[1,-1,-1,1][i]*turned.stokes_nm2[i],1e-12));
near(first.selected_nm2,turned.selected_nm2,1e-12);
check(sector(90).selected_nm2>10*first.selected_nm2);
check(sector(0,360).status==="quadrature_unresolved");
check(sector(0,360,6).status==="source_unresolved");
const ring=sector(0,360,24);
check(ring.status==="computed");
const segments=Array.from({length:6},(_,i)=>sector(60*i));
for(const key of ["s_nm2","p_nm2","collected_nm2","selected_nm2"])
  near(segments.reduce((s,v)=>s+v[key],0),ring[key],1e-12);

// At 45 degrees azimuth the supercritical transmitted lab-x dipole
// has P/S=-m i u (v+i u)/(v+i m² u). Check the signed circular signal.
const tiny=solve({...single,collection:{na:1.250001,inner_na:1.249999,
  span_deg:.001,azimuth_deg:45,analyzer:[0,0,1]}}).collection;
const u=.75,m=1.5,v2=m*m-1.25**2;
near(tiny.stokes_nm2[3]/tiny.s_nm2,2*m*u*(v2+m*m*u*u)/(v2+m**4*u*u));
near(tiny.selected_nm2/tiny.collected_nm2,(1+tiny.stokes_nm2[3]/tiny.collected_nm2)/2);
for(const [side,na,total] of [["upper",1,v.upper_nm2],["substrate",1.5,v.ordinary_nm2+v.supercritical_nm2]]) {
  const c=solve({...pair,collection:{side,na}}).collection;
  near(c.collected_nm2,total);
}
for(const bad of [{na:1.6},{na:1,span_deg:361},{na:.5,analyzer:[1,0,1]},
    {na:.7,stokes:[1,0,0,1]}]) {
  let failed=false;
  try { solve({...single,collection:bad}) } catch {failed=true}
  check(failed);
}


// Coherent mode and phase-step convention, independently recovered
// with both four-step inversion and phasefit's feasibility bounds.
const phasefit=require("../os_photonics/phasefit.cjs");
const obs={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,80],"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[8,2,1],"n":1.7}],"collection":{"inner_na":1.1,"na":1.4,"analyzer":[0,0,1],"span_deg":60,"azimuth_deg":0,"receive":{"source":"synthetic","irradiance_W_m2":1000000,"reference_sqrt_W":[1e-8,2e-8],"phase_rad":[0,1.5707963267948966,3.141592653589793,4.71238898038469]}}};
const receive=obs.collection.receive;
const port=o=>solve(o).collection.receive;
const result=port(obs);
check(result.status==="computed"&&result.efficiency<1);
near(result.efficiency,.6629625744);
for(const f of result.frames) {
  near((f.plus_W+f.minus_W)/(result.signal_W+result.reference_W),1);
  near((f.plus_W-f.minus_W-f.balanced_W)/result.reference_W,0);
}
const steps=result.frames.map(f=>f.balanced_W);
near((steps[0]-steps[2])/(4*result.cross_W[0]),1);
near((steps[1]-steps[3])/(4*result.cross_W[1]),1);
const bounds=phasefit({source:"synthetic",stationary:true,cross_limit_W:4e-16,
  frames:result.frames.map(f=>({...f,error_W:1e-19,phase_error_rad:0,saturated:false}))});
check(bounds.status==="bounded");
[bounds.real_W,bounds.imag_W].forEach(([a,b],i)=>check(a<=result.cross_W[i]&&result.cross_W[i]<=b));

const empty=port({...obs,cells:[{ijk:[0,0,0],n:1}]});
check(empty.status==="computed"&&empty.signal_W===0&&empty.efficiency===null);
for(const f of empty.frames) {
  near(f.plus_W/empty.reference_W,.5);
  near(f.minus_W/empty.reference_W,.5);
  near(f.balanced_W,0,0);
}
const move={...obs,origin_nm:[80,-40,80]};
const aligned=port({...move,collection:{...obs.collection,
  receive:{...receive,origin_xy_nm:[80,-40]}}});
aligned.amplitude_nm.forEach((v,i)=>near(v,result.amplitude_nm[i],1e-12));
check(Math.abs(port(move).cross_W[0]-result.cross_W[0])>1e-16);
const reversed=port({...obs,cells:obs.cells.slice().reverse()});
reversed.amplitude_nm.forEach((v,i)=>near(v,result.amplitude_nm[i],1e-12));

// First Born limit for one weak voxel: p/volume=(n²-1) E_bg/(4π).
// Integrate π(1+w) exp(i k z w) exactly in a homogeneous forward cone.
const index=1+1e-7,k=2*Math.PI/532,Z=80*k,volume=20**3;
const weak={...obs,cells:[{ijk:[0,0,0],n:index}],substrate_n:1,
  feedback_rtol:1e-12,collection:{na:.8,analyzer:[1,0,0],receive}};
const c=.6;
const factor=k*k*volume*(index**2-1)/(4*Math.sqrt(2*Math.PI*(1-c)));
function primitive(w) {
  const t=Z*(w-1);
  return [Math.cos(t)/Z**2+(1+w)*Math.sin(t)/Z,
    Math.sin(t)/Z**2-(1+w)*Math.cos(t)/Z];
}
const plain=port(weak);
plain.amplitude_nm.forEach((v,i)=>near(v/factor,primitive(1)[i]-primitive(c)[i],2e-7));

// Narrow supercritical sector along +y, x analyzer. The glass-side
// transfer factor is 2v/(v+i u). Omitting the phase of 1/w fails here.
const glass=port({...weak,substrate_n:1.5,collection:{...weak.collection,
  inner_na:1.249999,na:1.250001,azimuth_deg:90,span_deg:.001}});
const zeta=Math.sqrt(1.5**2-1.25**2);
const weight=k*k*volume*(index**2-1)/(4*Math.PI)*Math.sqrt(1.5*glass.solid_angle_sr)*
  2*zeta*Math.exp(-Z*.75)/(zeta*zeta+.75**2);
const re=.8*Math.cos(Z),im=-1.2*Math.sin(Z);
near(glass.amplitude_nm[0]/weight,zeta*re+.75*im,2e-7);
near(glass.amplitude_nm[1]/weight,zeta*im-.75*re,2e-7);

for (const bad of [{analyzer:null},{receive:{...receive,phase_rad:[]}},
    {receive:{...receive,origin_xy_nm:[1e5,0]}}]) {
  let failed=false;
  try { port({...obs,collection:{...obs.collection,...bad}}) } catch { failed=true }
  check(failed);
}


// Three local loss forms. Opposite helicities change the imaginary
// cross term's sign. Reflecting the geometry across y=0 interchanges
// the right and left incident Jones states.
const jcase={"task":"subvoxel","wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,32],"cells":[{"ijk":[0,0,0],"n":[1.8,0.08]},{"ijk":[1,0,1],"n":[2,0.1]},{"ijk":[0,1,1],"n":[1.3,0.06]}],"collection":{"inner_na":1.1,"na":1.4,"analyzer":[0,0,1],"span_deg":60,"azimuth_deg":0,"receive":{"source":"synthetic","irradiance_W_m2":1000000,"reference_sqrt_W":[1e-8,2e-8],"phase_rad":[0,1.5707963267948966,3.141592653589793,4.71238898038469]}},"polarization":[[1,0],[0,1]],"basis":true,"heat":{"source":"synthetic","irradiance_W_m2":1000000}};
const circ=solve(jcase);
check(circ.status==="computed"&&circ.basis.status==="computed"&&
  circ.heat.status==="computed"&&circ.basis.receive.status==="computed");
near(circ.heat.power_W*1e12,24.58709276);
near(circ.heat.integrated_W/circ.heat.power_W,1);
check(circ.basis.relative<1e-8&&circ.basis.receive.error_nm<1e-9);
const alternate=polarization=>solve({...jcase,polarization,basis:false});
const left=alternate([[1,0],[0,-1]]);
const linear=alternate([[1,0],[1,0]]);
const reflected=solve({...jcase,basis:false,collection:undefined,
  cells:jcase.cells.map(({ijk:[i,j,k],n})=>({ijk:[i,-j,k],n}))});
const phaseShift=alternate([[0,2],[-2,0]]);
const [real,imag]=circ.collection.receive.amplitude_nm;
near(phaseShift.collection.receive.amplitude_nm[0],-imag);
near(phaseShift.collection.receive.amplitude_nm[1],real);
circ.basis.matrices.forEach(({xx_nm2:A,yy_nm2:B,xy_nm2:[u,v]},i)=>{
  check(A*B>=u*u+v*v&&Math.abs(v)>1e-5);
  near(left.moments[i].absorption_nm2,(A+B)/2+v);
  near(circ.moments[i].absorption_nm2,(A+B)/2-v);
  near(linear.moments[i].absorption_nm2,(A+B)/2+u);
  near(reflected.heat.cells[i].power_W/left.heat.cells[i].power_W,1);
  near(phaseShift.heat.cells[i].power_W/circ.heat.cells[i].power_W,1);
  near(circ.heat.cells[i].interference_W*1e12,-v);
});

// Diagonal pair, matched host. At leading order n=1+η+iη yields
// A=kV 2η and Hxy=A 2 Re[α Gxy] with α=2η(1+i)V/(4π).
const eps=1e-5,t=k*20*Math.sqrt(2);
const pairWeak=solve({...jcase,substrate_n:1,collection:undefined,rtol:1e-13,
  cells:[[0,0,0],[1,1,0]].map(ijk=>({ijk,n:[1+eps,eps]}))});
const leading=k*20**3*2*eps;
const angular=(3-t*t)*(Math.cos(t)-Math.sin(t))+3*t*(Math.sin(t)+Math.cos(t));
const off=leading*eps*angular/(2*Math.PI*2**1.5);
for (const row of pairWeak.basis.matrices) {
  near(row.xx_nm2/leading,1,1e-5);
  near(row.xy_nm2[0]/off,1,5e-6);
  near(row.xy_nm2[1]/off,0,1e-8);
}

// Use actual occupied volumes and centroids, never the shifted field site.
const partial=solve({...sample,sphere:{...sphere,diameter_cells:2},
  polarization:[[1,.3],[.4,.2]],heat:jcase.heat});
near(partial.heat.cells.reduce((s,c)=>s+c.volume_m3,0)*1e27,4*Math.PI*60**3/3);
const cell=partial.heat.cells[0];
near(cell.center_m[0]*1e9,partial.moments[0].material_centroid_nm[0]);
near(cell.density_W_m3/partial.moments[0].absorption_density_per_nm,1e15,5);
const failed=solve({...jcase,feedback_steps:0});
check(failed.basis.status==="source_unresolved"&&failed.heat.status==="source_unresolved");
for(const change of [{polarization:[[0,0],[0,0]]},{heat:{source:"demo",irradiance_W_m2:1}},
    {polarization:"q"}]) {
  let bad=false;
  try { solve({...jcase,...change}) } catch {bad=true}
  check(bad);
}


// Finite ball correction. Keep both an improvement case and a loss
// counterexample at fixed geometry, validated against the multipole solve.
const closeSphere={"task":"subvoxel","wavelength_nm":27000,"substrate_n":1.5,"sphere":{"center_nm":[0,0,102],"radius_nm":100,"n":[2.5,0.12],"diameter_cells":3},"feedback_steps":32,"feedback_rtol":1e-9,"sphere_feedback":"uniform","heat":{"source":"synthetic","irradiance_W_m2":1000000}};
for (const wavelength_nm of [27000,5320]) {
  const e={...closeSphere,wavelength_nm};
  const grid=solve({...e,sphere_feedback:"point"}),updated=solve(e);
  const target=exact({wavelength_nm,substrate_n:e.substrate_n,radius_nm:100,
    height_nm:102,n:e.sphere.n,order:14,panels:5,heat:e.heat});
  const linearized=solve({...e,sphere_gradient:true});
  check(target.heat.status==="computed"&&linearized.status==="computed");
  const z=linearized.heat.centroid_m[2]*1e9,uniform=updated.heat.centroid_m[2]*1e9;
  const truth=target.heat.centroid_z_nm;
  check(linearized.diagnostics.gradient.before>1&&linearized.diagnostics.gradient.after<1e-12);
  check(linearized.diagnostics.balance<1e-7);
  if(wavelength_nm===5320) {
    check(uniform<102&&truth>102&&z>102);
    near(z,102.245989,2e-6);
    check(Math.abs(z-truth)<.08&&Math.abs(uniform-truth)>.6);
    check(Math.abs(linearized.absorption_nm2-target.absorption_nm2)<
      Math.abs(updated.absorption_nm2-target.absorption_nm2));
  } else {
    // Preserve a counterexample: no monotone improvement.
    near(z,100.698252,2e-6);
    check(Math.abs(z-truth)>Math.abs(uniform-truth));
  }
  check([grid,updated,target].every(r=>r.status==="computed"));
  const c=updated.diagnostics.consistency;
  check(c.before>.1&&c.after<1e-12);
  near(updated.heat.integrated_W/updated.heat.power_W,1);
  check(updated.diagnostics.balance<1e-7);
  const err=(r,key)=>Math.abs(r[key]/target[key]-1);
  for (const key of ["scattering_nm2","upper_nm2","supercritical_nm2"])
    check(err(updated,key)<err(grid,key));
  const loss=err(updated,"absorption_nm2"),old=err(grid,"absorption_nm2");
  if (wavelength_nm===27000) {
    check(loss<old);
    near(loss,.000743788,1e-7);
  } else {
    check(loss>old);
    near(loss,.008721009,1e-7);
  }
}
let unsupported=false;
try {solve({...single,sphere_feedback:"uniform"})} catch {unsupported=true}
check(unsupported);


// Independent small-size test of the odd part of the internal field.
// A trace-free linear gradient splits into a screened symmetric tensor
// (electric quadrupole) and unscreened antisymmetric tensor (curl).
const slowBall={...closeSphere,sphere_gradient:true,sphere_feedback:"point",
  sphere:{...closeSphere.sphere,center_nm:[0,0,1000]},
  substrate_n:1,wavelength_nm:500000,feedback_rtol:1e-11};
const slow=solve(slowBall);
check(slow.status==="computed");
const wave=2*Math.PI/slowBall.wavelength_nm;
const er=2*(2.5**2-.12**2)+3,ei=4*2.5*.12,den=er**2+ei**2;
for(const [axis,coord,sign] of [[0,2,1],[2,0,-1]]) {
  let re=0,im=0;
  for(const m of slow.moments) {
    const d=(m.center_nm[coord]-slowBall.sphere.center_nm[coord])/100;
    const weight=5*d*m.material_volume_nm3/slow.sphere.occupied_nm3;
    re+=weight*m.material_field[axis][0];
    im+=weight*m.material_field[axis][1];
  }
  const c=Math.cos(wave*1000)/(wave*100),s=Math.sin(wave*1000)/(wave*100);
  near(-im*c-re*s,sign/2+2.5*er/den,1e-6);
  near(re*c-im*s,-2.5*ei/den,1e-6);
}
check(solve({...slowBall,feedback_steps:0}).status==="feedback_unresolved");

// Hold the polar panels fixed and stress the azimuth rule with a wide pair.
const wide={...single,origin_nm:[0,0,48],cells:[...single.cells,{ijk:[20,1,1],n:1.7}]};
const az=[6,9,12,24].map(azimuth_nodes=>solve({...wide,azimuth_nodes}));
const refAz=az.at(-1);
check(az[0].status==="quadrature_unresolved"&&refAz.status==="computed");
check(Math.abs(az[0].scattering_nm2-refAz.scattering_nm2)>1e-4);
for(const key of ["upper_nm2","ordinary_nm2","supercritical_nm2","scattering_nm2"]) {
  near(one.diagnostics.azimuth_error_nm2[key],0,0);
  for(const row of az.slice(0,-1)) {
    const a=row.diagnostics.azimuth_error_nm2[key],b=refAz.diagnostics.azimuth_error_nm2[key];
    check(Math.abs(row[key]-refAz[key])<=a+b+1e-13);
    const [l,h]=row.diagnostics.polar_increment_nm2[key];
    const [low,high]=refAz.diagnostics.polar_increment_nm2[key];
    check(l<=high+1e-13&&low<=h+1e-13);
  }
}
check(az[2].diagnostics.azimuth_error_nm2.scattering_nm2<1e-9);

// A phase-sensitive receiver has a separate distance to its origin.
const sectorProbe={"na":1.48,"inner_na":0.5,"analyzer":[0,0,1],"receive":{"source":"synthetic","irradiance_W_m2":1000000,"origin_xy_nm":[-200,32],"reference_sqrt_W":[0.001,0],"phase_rad":[0,1]}};
for(const span_deg of [360,165,68]) {
  const rows=[6,12,24].map(azimuth_nodes=>solve({...wide,azimuth_nodes,
    collection:{...sectorProbe,span_deg}}).collection);
  const fine=rows.at(-1),B=fine.diagnostics.azimuth_bound;
  for(const row of rows.slice(0,-1)) {
    const b=row.diagnostics.azimuth_bound;
    for(const key of ["selected_nm2","collected_nm2","s_nm2","p_nm2"])
      near(row[key],fine[key],b.power_nm2+B.power_nm2+1e-13);
    row.stokes_nm2.forEach((s,i)=>near(s,fine.stokes_nm2[i],b.power_nm2+B.power_nm2+1e-13));
    const [x,y]=row.receive.amplitude_nm,[u,v]=fine.receive.amplitude_nm;
    check(Math.hypot(x-u,y-v)<=b.amplitude_nm+B.amplitude_nm+1e-13);
    row.receive.frames.forEach((s,i)=>near(s.balanced_W,fine.receive.frames[i].balanced_W,
      b.balanced_W+B.balanced_W+1e-22));
  }
  if(span_deg===360) {
    check(rows[0].receive.frames[0].balanced_W>1e-11&&fine.receive.frames[0].balanced_W<5e-13);
    check(rows[1].diagnostics.azimuth_bound.balanced_W<3e-15);
  }
}

// Tilted drive. Point normalization is at the center, voxel phase at origin.
for(const polarization of ["x","y"]) {
  const q={...single,angle_deg:56,polarization};
  const body=solve(q),dipole=point({...q,semiaxes_nm:[R,R,R],n:sphere.n,height_nm:32,
    polarization:polarization==="x"?"p":"s"});
  check(body.status==="computed"&&dipole.status==="computed");
  for(const key of ["absorption_nm2","supercritical_nm2","upper_nm2","scattering_nm2"])
    near(body[key],dipole[key]);
  const phi=-a*Math.cos(56*Math.PI/180);
  dipole.moment_nm3.forEach(([re,im],i)=>{
    const [u,v]=body.moments[0].moment_nm3[i];
    near(u,re*Math.cos(phi)-im*Math.sin(phi),1e-7);
    near(v,re*Math.sin(phi)+im*Math.cos(phi),1e-7);
  });
}
const tilt={"wavelength_nm":532,"substrate_n":1.5,"pitch_nm":20,"origin_nm":[0,0,48],"cells":[{"ijk":[0,0,0],"n":[1.5,0.02]},{"ijk":[2,1,1],"n":[1.7,0.03]}],"feedback_rtol":1e-10,"collection":{"na":1.48,"inner_na":0.5,"analyzer":[0,0,1],"receive":{"source":"synthetic","irradiance_W_m2":1000000,"origin_xy_nm":[0,0],"reference_sqrt_W":[0.001,0],"phase_rad":[0,1]}},"angle_deg":43,"incident_azimuth_deg":27,"polarization":[[1,0],[0,1]],"basis":true,"heat":{"irradiance_W_m2":1000000,"source":"synthetic"}};
const tilted=solve(tilt),offset=[71,-19];
const shiftedBody=solve({...tilt,origin_nm:[...offset,48],collection:{...tilt.collection,
  receive:{...tilt.collection.receive,origin_xy_nm:offset}}});
check(tilted.basis.receive.status==="computed"&&shiftedBody.basis.receive.status==="computed");
near(tilted.absorption_nm2,shiftedBody.absorption_nm2);
const waveShift=offset.reduce((sum,d,i)=>sum+d*tilted.illumination.direction[i],0)*2*Math.PI/532;
{
  const [x,y]=tilted.collection.receive.amplitude_nm;
  const [u,v]=shiftedBody.collection.receive.amplitude_nm;
  near(u,x*Math.cos(waveShift)-y*Math.sin(waveShift));
  near(v,x*Math.sin(waveShift)+y*Math.cos(waveShift));
}

// Recover independent diagonal effective polarizabilities with upper
// illumination, then enforce tangential continuity for lower incidence.
{
  const mul=([x,y],[u,v])=>[x*u-y*v,x*v+y*u];
  const div=(a,[x,y])=>mul(a,[x/(x*x+y*y),-y/(x*x+y*y)]);
  const alpha=["p","s","p"].map((polarization,i)=>{
    const d=point({...single,angle_deg:42,polarization,n:sphere.n,
      semiaxes_nm:[R,R,R],height_nm:32});
    return div(d.moment_nm3[i],d.drive[i]);
  });
  const m=1.5;
  for(const angle_deg of [0,30,Math.asin(1/m)*180/Math.PI,56]) {
    const theta=angle_deg*Math.PI/180,q=m*Math.sin(theta),c=Math.cos(theta);
    const w=q<=1?[Math.sqrt(1-q*q),0]:[0,Math.sqrt(q*q-1)];
    const A=Math.exp(-a*w[1])/Math.sqrt(m);
    const inc=[A*Math.cos(a*w[0]),A*Math.sin(a*w[0])];
    const H=mul(inc,div([2*m*c,0],[c+m*w[0],m*w[1]]));
    const E=mul(inc,div([2*m*c,0],[m*c+w[0],w[1]]));
    const expected=[mul(H,w),E,mul(H,[-q,0])];
    for(const polarization of ["x","y"]) {
      const r=solve({...single,angle_deg,polarization,incident_side:"substrate"});
      check(r.status==="computed"&&r.illumination.evanescent===(q>1));
      r.moments[0].moment_nm3.forEach(([x,y],i)=>{
        const [u,v]=(i===1)===(polarization==="y")?mul(alpha[i],expected[i]):[0,0];
        near(x,u,1e-6); near(y,v,1e-6);
      });
      near(r.balance_error_nm2,0,2e-8);
    }
  }
}
