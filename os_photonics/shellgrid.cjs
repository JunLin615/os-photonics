"use strict";

const voxeliter=require("./voxeliter.cjs");
const coatedsphere=require("./coatedsphere.cjs");
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const norm=([a,b])=>a*a+b*b;
const scale=([a,b],s)=>[a*s,b*s];
const div=(a,b)=>scale(mul(a,[b[0],-b[1]]),1/norm(b));
const one=[1,0],two=[2,0],pi=Math.PI;
const keys=["scattering_nm2","extinction_nm2","absorption_nm2",
            "core_absorption_nm2","shell_absorption_nm2"];
const difference=(a,b)=>Object.fromEntries(keys.map(k=>[k,a[k]-b[k]]));

const product = a=>a[0]*a[1]*a[2]
function check(ok,message) { if (!ok) throw new RangeError(message) }

// Area of a quadrant rectangle intersected with the disk on plane x.
function face(x,y,z) {
  const R2=1-x*x, R=Math.sqrt(R2)
  if (R2<=0) return 0
  if (y*y+z*z<=R2) return y*z
  const u=Math.min(y,R), v=Math.min(z,R)
  const du=Math.sqrt(Math.max(0,(R-u)*(R+u)))
  const dv=Math.sqrt(Math.max(0,(R-v)*(R+v)))
  return (u*du+v*dv+R2*(Math.atan2(u,du)-Math.atan2(dv,v)))/2
}

// Closed cut volume has zero vector area. Negate its planar contributions.
function surfaceVector(ijk,d,R) {
  const lo=ijk.map(i=>2*i/d-1),hi=ijk.map(i=>2*(i+1)/d-1)
  return ijk.map((_,i)=>{
    const j=(i+1)%3,k=(i+2)%3
    let area=0
    for(const y of [-lo[j],hi[j]]) for(const z of [-lo[k],hi[k]]){
      const at=x=>face(x,Math.abs(y),Math.abs(z))
      area+=Math.sign(y*z)*(at(lo[i])-at(hi[i]))
    }
    return area*R*R
  })
}

// Volume of a unit ball cut by an axis-aligned box. All coordinates
// are relative to the sphere center and scaled by the physical radius.
function ballBox(lo,hi) {
  const a=lo.map(v=>Math.max(-1,v)), b=hi.map(v=>Math.min(1,v))
  if (a.some((v,i)=>v>=b[i])) return 0
  if (Math.hypot(...a.map((v,i)=>Math.max(v,-b[i],0)))>=1) return 0
  const full=product(b.map((v,i)=>v-a[i]))
  if (Math.hypot(...a.map((v,i)=>Math.max(-v,b[i])))<=1) return full

  // Solid angle in one octant satisfying X>x and Y>y on the unit sphere.
  function pair(x,y) {
    const h2=1-x*x-y*y
    if (h2<=0) return 0
    const h=Math.sqrt(h2)
    return Math.atan2(h,x*y)-x*Math.atan2(h,y)-y*Math.atan2(h,x)
  }
  // Divergence theorem: three outer plane pieces plus spherical surface.
  // When the corner is outside the ball no triple cap overlap remains.
  function octant(x,y,z) {
    if (!x||!y||!z) return 0
    if (x*x+y*y+z*z<=1) return x*y*z
    const surface=Math.PI/2*(x+y+z-2)+pair(x,y)+pair(y,z)+pair(z,x)
    return (x*face(x,y,z)+y*face(y,z,x)+z*face(z,x,y)+surface)/3
  }
  let volume=0
  for (const x of [-a[0],b[0]]) for (const y of [-a[1],b[1]]) for (const z of [-a[2],b[2]])
    volume+=Math.sign(x*y*z)*octant(Math.abs(x),Math.abs(y),Math.abs(z))
  return Math.min(full,Math.max(0,volume))
}

function relative(index,host) {
  const p=typeof index==="number"?[index,0]:index;
  const eps=scale(mul(p,p),1/(host*host));
  check(eps[0]>0&&eps.every(Number.isFinite),"positive real permittivity required");
  return eps;
}

// g is static dipole polarizability divided by 3 h³/(4π).
// In a mixed cell the ordered model treats its occupied material as a
// concentric inclusion. The control sums two separate spherical responses.
function mix(c,s,fc,fs,host,ordered) {
  const fill=fc+fs, f=fc/fill;
  const single=e=>div(sub(e,one),add(e,two));
  let g, wc, ws;
  if (!ordered||!fc||!fs) {
    g=add(scale(single(c),fc),scale(single(s),fs));
    wc=fc*c[1]*9/norm(add(c,two));
    ws=fs*s[1]*9/norm(add(s,two));
  } else {
    const A=add(c,scale(s,2)), B=sub(c,s);
    const D=add(mul(add(s,two),A),scale(mul(sub(s,one),B),2*f));
    const N=add(mul(sub(s,one),A),scale(mul(add(scale(s,2),one),B),f));
    g=scale(div(N,D),fill);
    wc=fc*c[1]*81*norm(s)/norm(D);
    ws=fs*s[1]*9*(norm(A)+2*f*norm(B))/norm(D);
  }
  // Pass a full numerical cube to voxeliter. Preserve very small positive
  // losses through Im(eps_eff) = (wc+ws)/|1-g|² rather than cancellation.
  const eps=div(add(one,scale(g,2)),sub(one,g));
  const error=3*g[1]-wc-ws;
  eps[1]=(wc+ws)/norm(sub(one,g));
  const n=Math.sqrt((Math.hypot(...eps)+eps[0])/2);
  const effective=[host*n,host*eps[1]/(2*n)];
  check(n>0&&effective.every(Number.isFinite)&&Number.isFinite(error),
    "unresolved effective medium");
  return {g,wc,ws,effective,error};
}

module.exports=function shellgrid({wavelength_nm,radius_nm:R,core_radius_nm:r,
    core_n,shell_n,background_n:host=1,diameter_cells:d,max_cells=256,geometry_only=false,
    max_iterations,rtol,restart,balance_rtol,polar_nodes=8,azimuth_nodes=16}) {
  check(Number.isInteger(d)&&d>=2&&d<=11,"expected 2 to 11 cells across");
  const spec={wavelength_nm,radius_nm:R,core_radius_nm:r,core_n,shell_n,
    background_n:host,angles_deg:[0]};
  check(typeof geometry_only==="boolean"&&Number.isFinite(R)&&Number.isFinite(r)&&R>r&&r>0,
    "expected positive concentric radii and boolean geometry_only");
  const h=2*R/d,volume=h**3;
  const cells=[];
  let coreVolume=0,shellVolume=0;
  // Use dimensionless pitch coordinates and reflect each box into the same
  // octant before evaluating overlaps to retain reflection symmetry.
  for (let z=0;z<d;z++) for (let y=0;y<d;y++) for (let x=0;x<d;x++) {
    const ijk=[x,y,z], a=ijk.map(v=>Math.abs(v-(d-1)/2));
    function fraction(radius) {
      const b=radius/h;
      return ballBox(a.map(v=>(v-.5)/b),a.map(v=>(v+.5)/b))*b**3;
    }
    const total=fraction(R);
    if (!total) continue;
    const raw=fraction(r);
    check(raw<=total+1e-12&&total<=1+1e-12,"invalid nested geometry");
    const fc=Math.min(1,total,raw),fs=Math.min(1,total)-fc;
    coreVolume+=fc*volume;
    shellVolume+=fs*volume;
    cells.push({ijk,...(geometry_only?{outer_vector_area_nm2:surfaceVector(ijk,d,R)}:{}),
      core_fraction:fc,shell_fraction:fs,background_fraction:Math.max(0,1-fc-fs)});
  }
  const coreExact=4*pi*r**3/3,fullExact=4*pi*R**3/3;
  const whole=coreVolume+shellVolume;
  const geometry={diameter_cells:d,pitch_nm:h,origin_nm:Array(3).fill(-h*(d-1)/2),
    core_volume_nm3:coreVolume,shell_volume_nm3:shellVolume,
    core_error_nm3:coreVolume-coreExact,shell_error_nm3:shellVolume-(fullExact-coreExact)};
  check(Math.abs(coreVolume-coreExact)<=1e-9*coreExact&&
    Math.abs(shellVolume-(fullExact-coreExact))<=1e-9*(fullExact-coreExact),
    "unresolved clipped volumes");
  if(geometry_only)return {status:"geometry_only",geometry,cells};
  const target=coatedsphere(spec);
  const c=relative(core_n,host),s=relative(shell_n,host),k=2*pi*host/wavelength_nm;
  const matched=coatedsphere({...spec,core_radius_nm:Math.cbrt(3*coreVolume/(4*pi)),
    radius_nm:Math.cbrt(3*whole/(4*pi))});
  function model(ordered) {
    const materials=cells.map(t=>mix(c,s,t.core_fraction,t.shell_fraction,host,ordered));
    const request={task:"voxeliter",pitch_nm:h,origin_nm:geometry.origin_nm,
      wavelength_nm,background_n:host,polar_nodes,azimuth_nodes,max_cells,
      max_iterations,rtol,restart,balance_rtol,
      cells:cells.map(({ijk},i)=>({ijk,n:materials[i].effective}))};
    const {moments,...solver}=voxeliter(request);
    const result={...solver,static_loss_error:Math.max(...materials.map(t=>Math.abs(t.error)))};
    if (ordered) result.device=request;
    if (solver.status!=="converged") return result;
    let core=0,shell=0,error=0;
    const forward=[0,0];
    moments.forEach(({center_nm,exciting,moment_nm3,absorption_nm2},i)=>{
      const {g,wc,ws}=materials[i];
      const reaction=sub(one,mul([0,(k*h)**3/(2*pi)],g));
      const weight=k*volume*exciting.reduce((sum,v)=>sum+norm(v),0)/norm(reaction);
      const a=weight*wc,b=weight*ws;
      core+=a;
      shell+=b;
      error+=Math.abs(a+b-absorption_nm2);
      const phase=k*center_nm[2], [u,v]=moment_nm3[0];
      forward[0]+=k**3*(v*Math.cos(phase)-u*Math.sin(phase));
      forward[1]-=k**3*(u*Math.cos(phase)+v*Math.sin(phase));
      if (ordered) Object.assign(cells[i],{center_nm,core_absorption_nm2:a,shell_absorption_nm2:b});
    });
    check([core,shell,error,...forward].every(Number.isFinite),"unresolved cell loss");
    return {...result,core_absorption_nm2:core,shell_absorption_nm2:shell,
      partition_l1_nm2:error,forward_S2:forward,
      forward_error:Math.hypot(...sub(forward,target.angular[0].S2))};
  }
  const ordered=model(true);
  const separate=ordered.status==="over_budget"?null:model(false);
  const output={geometry,cells,target,matched_warnings:matched.warnings,ordered,separate};
  if (target.warnings.length||matched.warnings.length||
      ordered.status!=="converged"||separate?.status!=="converged")
    return {...output,status:"unresolved"};
  // Signed decomposition relative to the separate-inclusion control.
  return {...output,status:"computed",differences:{
    volume:difference(matched,target),mixing:difference(ordered,separate),
    control_remainder:difference(separate,matched),total:difference(ordered,target)}};
};
