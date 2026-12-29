"use strict";

const pi=Math.PI;
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale=([a,b],s)=>[a*s,b*s];
const norm=([a,b])=>a*a+b*b;
function div([a,b],[c,d]) {
  const s=Math.max(Math.abs(c),Math.abs(d));
  const u=c/s,v=d/s;
  return [((a/s)*u+(b/s)*v)/(u*u+v*v),((b/s)*u-(a/s)*v)/(u*u+v*v)];
}
const det=([a,b],[c,d])=>sub(mul(a,d),mul(b,c));
const positive=x=>Number.isFinite(x)&&x>0;
const one=[1,0], I=[0,1];

function index(n,host) {
  const p=typeof n==="number"?[n,0]:n;
  if (!Array.isArray(p)||p.length!==2||!positive(p[0])||!Number.isFinite(p[1])||p[1]<0)
    throw Error("expected passive absolute n or [n,kappa]");
  return scale(p,1/host);
}

// Regular Riccati-Bessel function and derivative by a power series.
// The independent irregular solution chi = -z y_l uses upward recurrence.
function radial(z,L) {
  if (!(Math.hypot(...z)>=1e-5&&Math.hypot(...z)<=6&&z[1]<=2))
    throw Error("require 1e-5 <= |k_medium r| <= 6 and Im(k_medium r) <= 2");
  const [x,y]=z;
  const sin=[Math.sin(x)*Math.cosh(y),Math.cos(x)*Math.sinh(y)];
  const cos=[Math.cos(x)*Math.cosh(y),-Math.sin(x)*Math.sinh(y)];
  const chi=[cos,add(div(cos,z),sin)];
  let lead=z;
  const rows=[];
  for (let l=1;l<=L;l++) {
    lead=scale(mul(lead,z),1/(2*l+1));
    let t=lead,psi=t,d=scale(t,l+1);
    for (let j=1;j<=36;j++) {
      t=scale(mul(t,mul(z,z)),-1/(2*j*(2*l+2*j+1)));
      psi=add(psi,t);
      d=add(d,scale(t,l+1+2*j));
    }
    const w=div(chi[l],z);
    rows[l]={regular:[psi,div(d,z)],irregular:[chi[l],sub(chi[l-1],scale(w,l))]};
    chi.push(sub(scale(w,2*l+1),chi[l-1]));
  }
  return rows;
}

function state([value,derivative],weight) {
  return [value,mul(weight,derivative)];
}

function combine(A,B,p,q) {
  return A.map((z,i)=>add(mul(z,p),mul(B[i],q)));
}

function inward([[a,b],[c,d]]) {
  return b*c-a*d;
}

function pattern(terms,angle_deg,k) {
  const mu=Math.cos(angle_deg*pi/180);
  let prev=0,p=1,S1=[0,0],S2=[0,0];
  for (const {l,a,b} of terms) {
    const w=(2*l+1)/(l*(l+1));
    const t=l*mu*p-(l+1)*prev;
    S1=add(S1,scale(add(scale(a,p),scale(b,t)),w));
    S2=add(S2,scale(add(scale(a,t),scale(b,p)),w));
    const old=p;
    p=((2*l+1)*mu*p-(l+1)*prev)/l;
    prev=old;
  }
  return {angle_deg,S1,S2,differential_nm2_sr:(norm(S1)+norm(S2))/(2*k*k)};
}

module.exports=function coatedsphere({wavelength_nm,radius_nm,core_radius_nm,
    core_n,shell_n,background_n:nb=1,angles_deg=[0,90,180],max_order}) {
  if (![wavelength_nm,radius_nm,core_radius_nm,nb].every(positive)||core_radius_nm>=radius_nm||
      !Array.isArray(angles_deg)||!angles_deg.every(t=>Number.isFinite(t)&&t>=0&&t<=180))
    throw Error("expected nested positive radii, wavelength, host and angles in [0,180]");
  const core=index(core_n,nb), shell=index(shell_n,nb);
  const k=2*pi*nb/wavelength_nm, x=k*radius_nm, y=k*core_radius_nm;
  const estimate=Math.ceil(x+4*Math.cbrt(x)+4), L=max_order??estimate;
  if (!Number.isInteger(L)||L<1||L>24) throw Error("expected 1 to 24 orders");
  const inside=radial(scale(core,y),L), inner=radial(scale(shell,y),L);
  const outer=radial(scale(shell,x),L), outside=radial([x,0],L);
  const terms=[];
  let scattering_nm2=0,extinction_nm2=0,core_absorption_nm2=0,shell_absorption_nm2=0;
  let wronskian_error=0;
  for (let l=1;l<=L;l++) {
    for (const table of [inside,inner,outer,outside]) {
      const {regular,irregular}=table[l];
      wronskian_error=Math.max(wronskian_error,Math.hypot(...add(det(regular,irregular),one)));
    }
    const J=outside[l].regular;
    const H=combine(J,outside[l].irregular,one,[0,-1]);
    function channel(wc,ws) {
      // Set the core regular coefficient temporarily to one. Transfer the
      // continuous radial state through the shell, then match J - c H.
      const A=state(inside[l].regular,wc);
      const U=state(inner[l].regular,ws), V=state(inner[l].irregular,ws);
      const D=det(U,V);
      const p=div(det(A,V),D), q=div(det(U,A),D);
      const B=combine(state(outer[l].regular,ws),state(outer[l].irregular,ws),p,q);
      const denominator=det(B,H);
      const c=div(det(B,J),denominator);
      const factor=norm(div(I,denominator));
      const coreLoss=inward(A)*factor;
      const shellLoss=inward(B)*factor-coreLoss;
      return {c,coreLoss,shellLoss};
    }
    const a=channel(div(one,core),div(one,shell)), b=channel(core,shell);
    const weight=2*pi*(2*l+1)/(k*k);
    const sca=weight*(norm(a.c)+norm(b.c)), ext=weight*(a.c[0]+b.c[0]);
    const coreLoss=weight*(a.coreLoss+b.coreLoss), shellLoss=weight*(a.shellLoss+b.shellLoss);
    scattering_nm2+=sca;
    extinction_nm2+=ext;
    core_absorption_nm2+=coreLoss;
    shell_absorption_nm2+=shellLoss;
    terms.push({l,a:a.c,b:b.c,scattering_nm2:sca,extinction_nm2:ext,
      core_absorption_nm2:coreLoss,shell_absorption_nm2:shellLoss});
  }
  const absorption_nm2=core_absorption_nm2+shell_absorption_nm2;
  const balance_error_nm2=extinction_nm2-scattering_nm2-absorption_nm2;
  if (![wronskian_error,balance_error_nm2].every(Number.isFinite)||wronskian_error>1e-8)
    throw Error("unresolved radial basis or flux");
  const warnings=[];
  if (Math.abs(balance_error_nm2)>1e-9*Math.max(Math.abs(extinction_nm2),scattering_nm2))
    warnings.push("flux_mismatch");
  if (L<estimate) warnings.push("check_order_truncation");
  if (Math.min(core_absorption_nm2,shell_absorption_nm2)<-1e-10*Math.abs(extinction_nm2))
    warnings.push("negative_layer_loss");
  return {size_parameter:x,max_order:L,estimated_order:estimate,terms,warnings,wronskian_error,
    scattering_nm2,extinction_nm2,absorption_nm2,core_absorption_nm2,shell_absorption_nm2,
    balance_error_nm2,angular:angles_deg.map(a=>pattern(terms,a,k))};
};
