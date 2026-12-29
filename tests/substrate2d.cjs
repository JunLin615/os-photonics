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
