"use strict";
const mie=require("./mie.cjs");
const voxeliter=require("./voxeliter.cjs");
const quadrature=voxeliter.quadrature;
const pi=Math.PI;
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale=([a,b],x)=>[a*x,b*x];
const conj=([a,b])=>[a,-b];
const abs2=([a,b])=>a*a+b*b;
const phase=x=>[Math.cos(x),Math.sin(x)];
const positive=x=>Number.isFinite(x)&&x>0;
const I=[0,1],minusI=[0,-1],one=[1,0];

const divide=(x,y)=>scale(mul(x,conj(y)),1/abs2(y));
const zero=()=>[0,0];

function solve(A,b) {
  const n=A.length;
  let min_pivot=Infinity;
  for (let i=0;i<n;i++) {
    let p=i;
    for (let j=i+1;j<n;j++) if (abs2(A[j][i])>abs2(A[p][i])) p=j;
    [A[i],A[p]]=[A[p],A[i]];
    [b[i],b[p]]=[b[p],b[i]];
    min_pivot=Math.min(min_pivot,Math.sqrt(abs2(A[i][i])));
    if (!(min_pivot>1e-11)) throw Error("unresolved multipole coupling");
    for (let j=i+1;j<n;j++) {
      const u=divide(A[j][i],A[i][i]);
      for (let k=i+1;k<n;k++) A[j][k]=sub(A[j][k],mul(u,A[i][k]));
      b[j]=sub(b[j],mul(u,b[i]));
    }
  }
  for (let i=n-1;i>=0;i--) {
    for (let j=i+1;j<n;j++) b[i]=sub(b[i],mul(A[i][j],b[j]));
    b[i]=divide(b[i],A[i][i]);
  }
  return {incident:b,min_pivot};
}

function angular(mu,L,visit) {
  let p=1,prev=0;
  for (let l=1;l<=L;l++) {
    visit(l,p,l*mu*p-(l+1)*prev);
    const old=p;
    p=((2*l+1)*mu*p-(l+1)*prev)/l;
    prev=old;
  }
}


function outgoing(x,mu,L,visit) {
  let prev=scale(mul(minusI,phase(x)),1/x),h=mul(prev,[1/x,-1]);
  angular(mu,L,(l,p,t)=>{
    const D=sub(prev,scale(h,l/x));
    visit(l,p,t,h,D);
    const next=sub(scale(h,(2*l+1)/x),prev);
    prev=h; h=next;
  });
}

// Project the other sphere's fields onto i H_r and E_r at the target
// surface. H is host-impedance scaled. The unknown regular M,N modes
// include their radial trace l(l+1) j_l(x)/x to limit dynamic range.
function couple(k,R,z,terms,L,nodes) {
  const x=k*R,{psi}=mie.external(x,L);
  const trace=array(L,i=>(i+1)*(i+2)*psi[i+1]/(x*x));
  const A=array(4*L,i=>array(4*L,j=>[+(i===j),0]));
  const b=[],response=[];
  for (let i=0;i<2;i++) {
    let f=phase(k*z[i]);
    for (const {l,a,b:mag} of terms[i]) {
      f=mul(f,I);
      const u=trace[l-1],drive=scale(f,u*(2*l+1)/(l*(l+1)));
      b.push(drive,mul(minusI,drive));
      response.push(scale(mag,-1/u),scale(a,-1/u));
    }
  }
  const direct=b.map((v,i)=>mul(v,response[i]));
  for (let i=0;i<2;i++) for (const {mu,weight} of quadrature(nodes)) {
    const s=Math.sqrt(1-mu*mu),Z=z[i]-z[1-i]+R*mu;
    const r=Math.hypot(R*s,Z),u=Z/r,v=R*s/r;
    const radial=s*v+mu*u,tangent=s*u-mu*v;
    const projections=[];
    angular(mu,L,(l,p)=>projections.push(weight*s*p*(2*l+1)/(2*l*(l+1))));
    outgoing(k*r,u,L,(l,p,t,h,D)=>{
      const same=add(scale(h,l*(l+1)*v*p*radial/(k*r)),scale(D,t*tangent));
      const cross=scale(h,p*tangent);
      const col=2*((1-i)*L+l-1);
      const block=[mul(same,response[col]),mul(cross,response[col+1]),
        mul(cross,response[col]),mul(same,response[col+1])];
      projections.forEach((w,j)=>{
        const row=2*(i*L+j);
        A[row][col]=sub(A[row][col],scale(block[0],w));
        A[row][col+1]=add(A[row][col+1],scale(block[1],w));
        A[row+1][col]=sub(A[row+1][col],scale(block[2],w));
        A[row+1][col+1]=sub(A[row+1][col+1],scale(block[3],w));
      });
    });
  }
  const {incident,min_pivot}=solve(A,b);
  const coeff=incident.map((v,i)=>mul(v,response[i]));
  const loss=terms.map((row,i)=>row.reduce((sum,{l,electric_loss,magnetic_loss})=>{
    const j=2*(i*L+l-1);
    const factor=2*pi/(k*k)*(l*(l+1)/trace[l-1])**2/(2*l+1);
    return sum+factor*(abs2(incident[j])*magnetic_loss+abs2(incident[j+1])*electric_loss);
  },0));
  const regular_incident=incident.map((value,j)=>scale(value,1/trace[Math.floor(j/2)%L]));
  return {coeff,direct,min_pivot,loss,regular_incident};
}

function field(k,z,L,coeff) {
  let Ex=one;
  for (let i=0;i<2;i++) {
    const mu=-Math.sign(z[i]);
    outgoing(k*Math.abs(z[i]),mu,L,(l,p,t,h,D)=>{
      const j=2*(i*L+l-1);
      Ex=add(Ex,scale(add(scale(mul(coeff[j],h),p),scale(mul(coeff[j+1],D),t)),mu));
    });
  }
  return Ex;
}

function far(k,z,L,coeff,mu) {
  let S1=zero(),S2=zero();
  for (let i=0;i<2;i++) {
    let f=phase(-k*z[i]*mu);
    angular(mu,L,(l,p,t)=>{
      const j=2*(i*L+l-1);
      f=mul(f,minusI);
      const B=mul(f,coeff[j]),A=mul(f,mul(I,coeff[j+1]));
      S1=sub(S1,add(scale(B,t),scale(A,p)));
      S2=sub(S2,add(scale(B,p),scale(A,t)));
    });
  }
  return {S1,S2,differential_nm2_sr:(abs2(S1)+abs2(S2))/(2*k*k)};
}

function evaluate(k,R,z,terms,L,nodes) {
  const {coeff,direct,min_pivot,loss,regular_incident}=couple(k,R,z,terms.map(row=>row.slice(0,L)),L,nodes);
  const scattering_nm2=quadrature(nodes).reduce((a,{mu,weight})=>
    a+2*pi*weight*far(k,z,L,coeff,mu).differential_nm2_sr,0);
  const forward=far(k,z,L,coeff,1).S2;
  const extinction_nm2=4*pi*forward[0]/(k*k),absorption_nm2=loss[0]+loss[1];
  return {order:L,nodes,min_pivot,forward,midpoint_Ex:field(k,z,L,coeff),
    single_pass_Ex:field(k,z,L,direct),sphere_absorption_nm2:loss,scattering_nm2,
    extinction_nm2,absorption_nm2,balance_error_nm2:extinction_nm2-scattering_nm2-absorption_nm2,coeff,regular_incident};
}

// Center mask with an empty z=0 lattice plane. Track the actual gap
// and centroids so a fictitious resolved gap cannot masquerade as data.
function grid(d,R,z,indices,wavelength_nm,host,k) {
  if (!Number.isInteger(d)||d<2||d>10) throw Error("expected 2 to 10 diameter cells");
  const h=2*R/d,offset=(d-1)/2,cells=[];
  const layer=Math.ceil((z[1]+R)/h);
  let first=Infinity,sum=0;
  for (let j=1;j<=layer;j++) for (let y=0;y<d;y++) for (let x=0;x<d;x++) {
    if (Math.hypot((x-offset)*h,(y-offset)*h,j*h-z[1])>R) continue;
    for (const sign of [-1,1]) cells.push({ijk:[x,y,sign*j],n:indices[(sign+1)/2]});
    first=Math.min(first,j);
    sum+=j*h;
  }
  if (!cells.length) return {status:"empty_grid"};
  const device={task:'voxeliter',pitch_nm:h,origin_nm:[-offset*h,-offset*h,0],cells,
    wavelength_nm,background_n:host,polar_nodes:12,azimuth_nodes:24};
  const model=voxeliter(device);
  const {status,residual,scattering_nm2,absorption_nm2,extinction_nm2,balance_error_nm2}=model;
  const centroid=2*sum/cells.length;
  const out={status,residual,cells:cells.length,pitch_nm:h,gap_nm:(2*first-1)*h,
    centers_nm:[-centroid,centroid],volume_error_nm3:cells.length*h**3-8*pi*R**3/3};
  if (status!=="converged") return out;
  let Ex=one;
  const loss=[0,0];
  for (const {center_nm:r,moment_nm3:p,absorption_nm2:power} of model.moments) {
    const distance=Math.hypot(...r),u=r.map(x=>-x/distance);
    const axial=u.reduce((a,x,i)=>add(a,scale(p[i],u[0]*x)),zero());
    const radiative=scale(sub(p[0],axial),k*k);
    const induction=mul([1/distance**2,-k/distance],sub(scale(axial,3),p[0]));
    Ex=add(Ex,scale(mul(phase(k*distance),add(radiative,induction)),1/distance));
    loss[+(r[2]>0)]+=power;
  }
  return {...out,device,scattering_nm2,absorption_nm2,extinction_nm2,balance_error_nm2,
    midpoint_Ex:Ex,sphere_absorption_nm2:loss};
}

// Regular radial waves by series, independent of the logarithmic
// derivative and absorption factors in mie.cjs.
function regular(z,L) {
  let lead=one;
  return array(L,i=>{
    const l=i+1;
    lead=scale(mul(lead,z),1/(2*l+1));
    let j=lead,d=scale(lead,l+1),term=lead;
    for (let p=1;p<=36;p++) {
      term=scale(mul(term,mul(z,z)),-1/(2*p*(2*l+2*p+1)));
      j=add(j,term);
      d=add(d,scale(term,l+1+2*p));
      if (abs2(term)<1e-36*abs2(lead)) break;
    }
    return {j,D:divide(d,z),radial:scale(divide(j,z),l*(l+1))};
  });
}

// Match tangential E,H to the coupled regular incident waves on
// each surface. Cramer's numerator j D_h - h D_j is i/x².
function interior(model,i,x,m) {
  const L=model.order,inside=regular(scale(m,x),L),coeff=[];
  outgoing(x,0,L,(l,p,t,h,D)=>{
    const {j,D:d}=inside[l-1],offset=2*(i*L+l-1);
    const mag=sub(mul(j,D),mul(mul(m,d),h));
    const elec=sub(mul(mul(m,j),D),mul(d,h));
    const numerator=scale(I,1/(x*x));
    coeff.push({B:mul(model.regular_incident[offset],divide(numerator,mag)),
      A:mul(model.regular_incident[offset+1],divide(numerator,elec))});
  });
  return coeff;
}

function integrateHeat(model,i,R,z,k,m,n,irradiance) {
  const coeff=interior(model,i,k*R,m);
  const loss=2*k*m[0]*m[1],nodes=quadrature(n),rings=[];
  let total=0,facing=0,outer=0,first=0,volume=0;
  for (const r of nodes) {
    const radius_nm=R*(1+r.mu)/2;
    const basis=regular(scale(m,k*radius_nm),model.order);
    for (const polar of nodes) for (const sign of [-1,1]) {
      const mu=sign*(1+polar.mu)/2,s=Math.sqrt(1-mu*mu);
      const z_nm=z+mu*radius_nm;
      const volume_nm3=pi*R*r.weight*polar.weight*radius_nm**2/2;
      let Er=zero(),Et=zero(),F=zero();
      angular(mu,model.order,(l,p,t)=>{
        const {B,A}=coeff[l-1],{j,D,radial}=basis[l-1];
        const M=mul(B,j),N=mul(A,D);
        Er=add(Er,scale(mul(A,radial),s*p));
        Et=add(Et,add(scale(M,p),scale(N,t)));
        F=add(F,add(scale(M,t),scale(N,p)));
      });
      // Loss density is U cos²φ + V sin²φ. The azimuthal mean is
      // exact, including all cross terms between different orders.
      const U=loss*(abs2(Er)+abs2(Et)),V=loss*abs2(F);
      const absorption_nm2=volume_nm3*(U+V)/2;
      const xz_W_m3=U*irradiance*1e9,yz_W_m3=V*irradiance*1e9;
      if (![xz_W_m3,yz_W_m3,absorption_nm2].every(Number.isFinite))
        throw Error("unresolved material loss");
      rings.push({radius_nm,mu,rho_nm:radius_nm*s,z_nm,volume_nm3,xz_W_m3,yz_W_m3,
        absorption_nm2,power_W:absorption_nm2*irradiance*1e-18});
      total+=absorption_nm2;
      volume+=volume_nm3;
      first+=z_nm*absorption_nm2;
      if (sign*z<0) facing+=absorption_nm2;
      else outer+=absorption_nm2;
    }
  }
  return {rings,volume_nm3:volume,absorption_nm2:total,power_W:total*irradiance*1e-18,
    facing_W:facing*irradiance*1e-18,outer_W:outer*irradiance*1e-18,
    centroid_nm:total?[0,0,first/total]:null};
}

function heatMap(options,indices,host,k,R,z,fine,lower,resolved,rtol) {
  const {irradiance_W_m2:I,nodes=6}=options;
  if (!positive(I)||!Number.isInteger(nodes)||nodes<2||nodes>12)
    throw Error("expected positive irradiance and 2 to 12 base heat nodes");
  let metric=0,total_W=0;
  const spheres=indices.map((index,i)=>{
    const m=scale(typeof index==="number"?[index,0]:index,1/host);
    const size=k*R*Math.hypot(...m);
    if (!(size>=.03&&size<=6)) throw Error("require 0.03 ≤ internal kR modulus ≤ 6 for heat");
    const run=(model,n)=>integrateHeat(model,i,R,z[i],k,m,n,I);
    const full=run(fine,2*nodes),coarse=run(fine,nodes),low=run(lower,2*nodes);
    const modal=fine.sphere_absorption_nm2[i],modal_W=modal*I*1e-18;
    const modal_error_nm2=full.absorption_nm2-modal;
    const quadrature_l1_W=Math.abs(full.facing_W-coarse.facing_W)+Math.abs(full.outer_W-coarse.outer_W);
    let order_l1_W=0;
    full.rings.forEach((ring,j)=>{
      const q=low.rings[j];
      order_l1_W+=(Math.abs(q.xz_W_m3-ring.xz_W_m3)+Math.abs(q.yz_W_m3-ring.yz_W_m3))*
        ring.volume_nm3*.5e-27;
    });
    const error=Math.max(Math.abs(modal_error_nm2)*I*1e-18,quadrature_l1_W,order_l1_W);
    metric=Math.max(metric,error/Math.max(full.power_W,Math.abs(modal_W),Number.MIN_VALUE));
    total_W+=full.power_W;
    return {...full,center_z_nm:z[i],modal_W,modal_error_nm2,quadrature_l1_W,order_l1_W};
  });
  if (![metric,total_W].every(Number.isFinite)) throw Error("unresolved heat integral");
  return {status:resolved&&metric<=rtol?"computed":"unresolved",irradiance_W_m2:I,
    nodes:2*nodes,total_W,metric,spheres};
}

module.exports=function dimer({radius_nm:R,gap_nm:g,indices,wavelength_nm,background_n:host=1,
    order:L=10,angles_deg=[0,90,180],diameter_cells,heat,rtol=1e-3}) {
  if (![R,g,wavelength_nm,host,rtol].every(positive)||!Array.isArray(indices)||indices.length!==2||
      !Array.isArray(angles_deg)||angles_deg.length>1024||!angles_deg.every(x=>Number.isFinite(x)&&x>=0&&x<=180)||
      !Number.isInteger(L)||L<4||L>15) throw Error("invalid dimer geometry, angles or order");
  const k=2*pi*host/wavelength_nm,x=k*R,z=[-R-g/2,R+g/2];
  if (!(x>=.03&&x<=3&&k*(2*R+g)<=12&&g>=R*.02))
    throw Error("require 0.03 ≤ kR ≤ 3, gap ≥ 0.02R and k separation ≤ 12");
  const terms=indices.map(n=>mie({n,wavelength_nm,radius_nm:R,background_n:host,
    max_order:L,angles_deg:[]}).terms);
  const fine=evaluate(k,R,z,terms,L,4*L+12);
  const lower=evaluate(k,R,z,terms,L-2,4*L+12);
  const sparse=evaluate(k,R,z,terms,L,2*L+8);
  const power=Math.max(Number.MIN_VALUE,Math.abs(fine.extinction_nm2),
    fine.scattering_nm2+Math.abs(fine.absorption_nm2));
  function change(primary,other) {
    const midpoint=sub(primary.midpoint_Ex,other.midpoint_Ex);
    const scattering_nm2=primary.scattering_nm2-other.scattering_nm2;
    const absorption_nm2=primary.absorption_nm2-other.absorption_nm2;
    const extinction_nm2=primary.extinction_nm2-other.extinction_nm2;
    const sphere_absorption_nm2=primary.sphere_absorption_nm2.map((v,i)=>v-other.sphere_absorption_nm2[i]);
    return {scattering_nm2,absorption_nm2,extinction_nm2,sphere_absorption_nm2,
      power_relative:Math.max(...[scattering_nm2,absorption_nm2,extinction_nm2,
        ...sphere_absorption_nm2].map(Math.abs))/power,
      midpoint_Ex:midpoint,field_error:Math.hypot(...midpoint)};
  }
  const order_change=change(fine,lower),sampling_change=change(fine,sparse);
  const metric=Math.max(Math.abs(fine.balance_error_nm2)/power,order_change.power_relative,
    order_change.field_error,sampling_change.power_relative,sampling_change.field_error);
  if (!Number.isFinite(metric)) throw Error("unresolved multipole response");
  const {coeff,regular_incident,...result}=fine;
  const status=metric>rtol?"unresolved":"computed";
  const angular=angles_deg.map(angle_deg=>({angle_deg,...far(k,z,L,coeff,Math.cos(angle_deg*pi/180))}));
  const output={status,centers_nm:z,...result,angular,
    diagnostics:{metric,rtol,order_change,sampling_change}};
  if (diameter_cells!==undefined) {
    output.voxel=grid(diameter_cells,R,z,indices,wavelength_nm,host,k);
    if (output.voxel.status==="converged"&&status==="computed") {
      output.voxel.difference=change(output.voxel,fine);
    }
  }
  if (heat!==undefined) output.heat=heatMap(heat,indices,host,k,R,z,fine,lower,status==='computed',rtol);
  return output;
};
