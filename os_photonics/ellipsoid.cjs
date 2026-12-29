"use strict";
const voxeliter=require("./voxeliter.cjs");
const pi=Math.PI;
const positive=x=>Number.isFinite(x)&&x>0;
const product=a=>a[0]*a[1]*a[2];
const norm=([x,y])=>x*x+y*y;
const scale=([x,y],s)=>[x*s,y*s];
const subtract=([a,b],[c,d])=>[a-c,b-d];
const basis=i=>[0,1,2].map(j=>+(i===j));
function check(ok,msg) { if (!ok) throw Error(msg) }

// Semiaxes normalized by the smallest. Use s = t^-2 - 1 to bring
// the classical electrostatic depolarization integral onto [0,1].
function factors(axes,N) {
  const size=Math.min(...axes),a=axes.map(x=>x/size);
  const L=[0,0,0];
  for (let i=1;i<=N;i++) {
    const t=i/N;
    const q=a.map(v=>(1-t)*(1+t)+(v*t)**2);
    const w=(i===N?1:i%2?4:2)*product(a)*t*t/(3*N*Math.sqrt(product(q)));
    for (let j=0;j<3;j++) L[j]+=w/q[j];
  }
  return L;
}

function reference(axes,volume,contrast,k) {
  const coarse=factors(axes,512),L=factors(axes,1024);
  const quadrature_change=Math.max(...L.map((x,i)=>Math.abs(x-coarse[i])));
  const sum_error=L.reduce((a,b)=>a+b,0)-1;
  check(L.every(positive)&&Math.abs(sum_error)<1e-6&&quadrature_change<1e-5,
    "unresolved shape integral");
  const [x,y]=contrast;
  const channels=L.map((l,i)=>{
    const D=norm([1+l*x,l*y]);
    const internal=[(1+l*x)/D,-l*y/D];
    const moment_nm3=scale([x+l*norm(contrast),y],volume/(4*pi*D));
    const scattering_nm2=8*pi/3*k**4*norm(moment_nm3);
    const absorption_nm2=k*volume*y/D;
    check([...internal,...moment_nm3,scattering_nm2,absorption_nm2].every(Number.isFinite),
      "singular polarizability");
    return {axis:"xyz"[i],internal,moment_nm3,scattering_nm2,absorption_nm2};
  });
  return {semiaxes_nm:axes,volume_nm3:volume,depolarization:L,sum_error,quadrature_change,channels};
}

function difference(a,b) {
  return {moment_nm3:subtract(a.moment_nm3,b.moment_nm3),
    scattering_nm2:a.scattering_nm2-b.scattering_nm2,
    absorption_nm2:a.absorption_nm2-b.absorption_nm2};
}

module.exports=function ellipsoid({semiaxes_nm:axes,n,wavelength_nm,background_n:host=1,
    diameter_cells:d,max_cells,rtol,restart,max_iterations,balance_rtol,
    polar_nodes=6,azimuth_nodes=12}) {
  const index=typeof n==="number"?[n,0]:n;
  check(Array.isArray(axes)&&axes.length===3&&axes.every(positive)&&
    positive(wavelength_nm)&&positive(host)&&Array.isArray(index)&&index.length===2&&
    positive(index[0])&&Number.isFinite(index[1])&&index[1]>=0,
    "expected positive semiaxes, vacuum wavelength, real host and passive n");
  const [u,v]=index.map(x=>x/host);
  const contrast=[(u-1)*(u+1)-v*v,2*u*v];
  const k=2*pi*host/wavelength_nm,R=Math.max(...axes),V=4*pi*product(axes)/3;
  check(positive(k)&&positive(V),"unresolved physical scale");
  const target=reference(axes,V,contrast,k);
  const size={host_ka:k*R,internal_ka:k*R*Math.hypot(u,v)};
  check(Object.values(size).every(positive),"unresolved size parameter");
  if (d===undefined) return {status:"static",size,target};
  check(Number.isInteger(d)&&d>=2&&d<=20,"expected 2 to 20 cells across longest diameter");

  const pitch_nm=2*R/d,origin_nm=axes.map(()=>-pitch_nm*(d-1)/2);
  const cells=[],sums=[0,0,0];
  for (let z=0;z<d;z++) for (let y=0;y<d;y++) for (let x=0;x<d;x++) {
    const ijk=[x,y,z],pos=ijk.map(j=>pitch_nm*(j-(d-1)/2));
    if (pos.reduce((a,b,j)=>a+(b/axes[j])**2,0)>1) continue;
    cells.push({ijk,n});
    // Uniform cube second moment includes the variance around its center.
    pos.forEach((p,j)=>{ sums[j]+=p*p+pitch_nm**2/12 });
  }
  const device={task:"voxeliter",wavelength_nm,background_n:host,pitch_nm,origin_nm,cells,
    max_cells,rtol,restart,max_iterations,balance_rtol,polar_nodes,azimuth_nodes};
  if (!cells.length) return {status:"empty_grid",size,target,diameter_cells:d};
  const volume=cells.length*pitch_nm**3;
  const scaled=axes.map(a=>a*Math.cbrt(volume/V));
  const sameShape=reference(scaled,volume,contrast,k);
  const rms=sums.map(s=>Math.sqrt(s/cells.length));
  const equivalent=rms.map(x=>x*Math.cbrt(3*volume/(4*pi*product(rms))));
  const sameAspect=reference(equivalent,volume,contrast,k);
  const geometry={diameter_cells:d,volume_error_nm3:volume-V,rms_nm:rms,
    volume_matched:sameShape,aspect_matched:sameAspect};
  const runs=[];
  for (let i=0;i<3;i++) {
    const direction=basis(i===2?1:2),polarization=basis(i);
    const {moments,...result}=voxeliter({...device,direction,polarization});
    const run={...result,axis:"xyz"[i],direction,polarization};
    runs.push(run);
    if (result.status==="over_budget") break;
    if (result.status!=="converged") continue;
    const net=[[0,0],[0,0],[0,0]];
    for (const {moment_nm3} of moments) moment_nm3.forEach(([a,b],j)=>{
      net[j][0]+=a;
      net[j][1]+=b;
    });
    run.net_moment_nm3=net;
    run.moment_nm3=net[i];
    const A=target.channels[i],B=sameShape.channels[i],C=sameAspect.channels[i];
    run.differences={volume:difference(B,A),aspect:difference(C,B),
      remainder:difference(run,C),total:difference(run,A)};
  }
  const status=runs.every(r=>r.status==="converged")?"computed":"unresolved";
  return {status,size,target,device,geometry,runs};
};
