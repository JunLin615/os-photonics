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
  return {coeff,direct,min_pivot,loss};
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
  const {coeff,direct,min_pivot,loss}=couple(k,R,z,terms.map(row=>row.slice(0,L)),L,nodes);
  const scattering_nm2=quadrature(nodes).reduce((a,{mu,weight})=>
    a+2*pi*weight*far(k,z,L,coeff,mu).differential_nm2_sr,0);
  const forward=far(k,z,L,coeff,1).S2;
  const extinction_nm2=4*pi*forward[0]/(k*k),absorption_nm2=loss[0]+loss[1];
  return {order:L,nodes,min_pivot,forward,midpoint_Ex:field(k,z,L,coeff),
    single_pass_Ex:field(k,z,L,direct),sphere_absorption_nm2:loss,scattering_nm2,
    extinction_nm2,absorption_nm2,balance_error_nm2:extinction_nm2-scattering_nm2-absorption_nm2,coeff};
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

module.exports=function dimer({radius_nm:R,gap_nm:g,indices,wavelength_nm,background_n:host=1,
    order:L=10,angles_deg=[0,90,180],diameter_cells,rtol=1e-3}) {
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
  const {coeff,...result}=fine;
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
  return output;
};
