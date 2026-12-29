"use strict";
const finite=require("../os_photonics/finite.cjs");
const run=require("../os_photonics/substrate2d.cjs");
const sample={"task":"substrate2d","wavelength_nm":532,"pitch_nm":20,"indices":[[1.3,[1.45,0.02],1.3]],"substrate_n":1.5,"gap_nm":30,"polarization":"TM","angle_deg":25};
const pi=Math.PI,k=2*pi/532;
const norm=([a,b])=>a*a+b*b;
function near(a,b,tol=1e-10) { if (!(Math.abs(a-b)<=tol)) throw Error(a+" vs "+b) }
function check(ok) {if (!ok) throw Error("substrate2d check failed")}
for (const polarization of ["TE","TM"]) {
  const tm=polarization==="TM";
  const calc=change=>run({...sample,polarization,...change});
  const a=sample.angle_deg*pi/180,c=Math.cos(a),s=Math.sin(a);
  const host=calc({substrate_n:1});
  const bare=finite({...sample,polarization});
  near(host.scattering_nm,bare.scattering_nm);
  near(host.absorption_nm,bare.absorption_nm);
  near(host.supercritical_nm,0);
  const phase=k*c*host.center_z_nm;
  for (const field of tm?["Ex","Ez"]:["Ey"]) {
    const [x,y]=bare[field][0][1];
    near(host[field][0][1][0],x*Math.cos(phase)-y*Math.sin(phase));
    near(host[field][0][1][1],x*Math.sin(phase)+y*Math.cos(phase));
  }
  const empty=calc({indices:[[1]],angle_deg:0});
  near(empty.scattering_nm,0);
  const [x,y]=(tm?empty.Ex:empty.Ey)[0][0];
  near(x,.8*Math.cos(40*k));
  near(y,-1.2*Math.sin(40*k));
  const r=calc({});
  check(r.status==="computed"&&r.supercritical_nm>0);
  near(r.balance_error_nm,0);
  const mirror=calc({angle_deg:-sample.angle_deg});
  near(mirror.lower_nm,r.lower_nm);
  near(mirror.upper_nm,r.upper_nm);

  // Independent uniform quadrature in substrate angle for a single
  // centered source, combining the two signs of transverse frequency.
  // Opposite directions cancel the cross term between x and z.
  const n=1.3,m=1.5,N=40000,cell=calc({indices:[[n]]});
  const critical=Math.asin(1/m);
  const P=(k*20)**4*(n*n-1)**2;
  const X=norm((tm?cell.Ex:cell.Ey)[0][0]),Z=tm?norm(cell.Ez[0][0]):0;
  for (const [lo,hi,expected] of [[0,critical,cell.ordinary_nm],[critical,pi/2,cell.supercritical_nm]]) {
    let integral=0;
    for (let i=0;i<N;i++) {
      const theta=lo+(hi-lo)*(i+.5)/N,q=m*Math.sin(theta),v=m*Math.cos(theta);
      const w=Math.sqrt(Math.abs(1-q*q)),g=(tm?m*m:1)*w;
      const transfer=4*v*v*(tm?m*m:1)/(q<1?(v+g)**2:v*v+g*g);
      const power=tm?w*w*X+q*q*Z:X;
      integral+=power*transfer*(q>1?Math.exp(-2*k*40*w):1);
    }
    near(integral*P*(hi-lo)/(4*pi*k*N)/expected,1,2e-6);
  }
}
const brewster=run({...sample,angle_deg:Math.atan(1.5)*180/pi});
near(brewster.reflection[0],0);
const image=run({...sample,indices:[[1]],wavelength_nm:1e6,panels:12});
const electrostatic=(1.5**2-1)/(1.5**2+1)/(2*pi*(2*2*pi*40/1e6)**2);
for (const i of [0,3]) near(image.self_reflected[i][0]/electrostatic,1,3e-6);
const coarse=run({...sample,gap_nm:0,indices:[Array(8).fill(1.5)],panels:1});
check(coarse.status==="unresolved"&&coarse.diagnostics.field_change>.001);
near(coarse.balance_error_nm,0);
let rejected=false;
try { run({...sample,substrate_n:.9}) } catch { rejected=true }
check(rejected);

// Weak-contrast static rectangle. For horizontal drive the two end faces
// carry opposite uniform line charge. The dielectric image reverses them.
const delta=1e-5,nWeak=Math.sqrt(1+delta),rho=1.25/3.25;
const electro={...sample,angle_deg:0,gap_nm:0,wavelength_nm:1e6,panels:8};
const slope=(-2*Math.atan(1/3)+rho*(Math.atan(1)-Math.atan(1/3)))/pi;
for (const tm_cell of ["point","image","square"]) {
  const background=run({...electro,tm_cell,indices:[[1,1,1]]});
  const weak=run({...electro,tm_cell,indices:[[nWeak,nWeak,nWeak]]});
  check(weak.status==="computed");
  const response=(weak.Ex[0][1][0]/background.Ex[0][1][0]-1)/delta;
  if (tm_cell==="square") near(response,slope,2e-6);
  else check(Math.abs(response-slope)>.02);
  // Direct center is excluded here. Closed image of a touching square.
  const h=20*2*pi/1e6;
  const ratio=background.self_reflected[0][0]*2*pi*h*h/rho;
  near(ratio,tm_cell==="point"?1:2*(Math.atan(1)-Math.atan(1/3)),1e-6);
}

// Direct spatial integration for a displaced probe above and to the
// right of a uniform square. Check signs of the off-diagonal image.
const N=300;
let parallel=0,normal=0;
for (let j=0;j<N;j++) for (let i=0;i<N;i++) {
  const x=.5+(i+.5)/N,depth=(j+.5)/N;
  for (const [z,amplitude] of [[depth-1.5,1],[-depth-1.5,-rho]]) {
    const f=amplitude/(2*pi*N*N*(x*x+z*z)**2);
    parallel+=f*(x*x-z*z);
    normal+=f*2*x*z;
  }
}
const displaced=run({...electro,tm_cell:"square",indices:[[1,1],[nWeak,1]]});
const absent=run({...electro,tm_cell:"square",indices:[[1,1],[1,1]]});
near((displaced.Ex[0][1][0]-absent.Ex[0][1][0])/(.8*delta),parallel,2e-6);
near(displaced.Ez[0][1][0]/(.8*delta),normal,2e-6);

const corrected=run({...sample,gap_nm:0,indices:[Array(8).fill(1.5)],panels:1,tm_cell:"image"});
check(corrected.diagnostics.field_change<coarse.diagnostics.field_change/10);
for (const tm_cell of ["image","square"]) {
  const r=run({...sample,gap_nm:0,tm_cell});
  near(r.balance_error_nm,0);
  const beam=require("../os_photonics/subfocus.cjs");
  const result=beam({source:"synthetic",device:{...sample,gap_nm:0,angle_deg:undefined,tm_cell},
    power_W:.001,length_y_m:1e-5,pupil:[{range_deg:[-45,45],amplitude:[1,0]}]});
  check(result.status==="computed");
  near(result.balance,0);
  near(result.generation_W_m3[0][1]*4e-16*1e-5/result.absorbed_W,1);
}
