"use strict";
const ellipsoid=require("./ellipsoid.cjs");
const pi=Math.PI;
const norm=([r,i])=>r*r+i*i;
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale=([r,i],s)=>[s*r,s*i];
const conj=([r,i])=>[r,-i];
const div=(x,y)=>scale(mul(x,conj(y)),1/norm(y));
const phase=x=>[Math.cos(x),Math.sin(x)];
const positive=x=>Number.isFinite(x)&&x>0;

// Eight-point Gauss-Legendre on each of N panels.
function integrate(end,N,visit) {
  const half=end/(2*N);
  for (let j=0;j<N;j++) for (const [node,weight] of [
    [.1834346424956498,.362683783378362],
    [.525532409916329,.3137066458778873],
    [.7966664774136267,.2223810344533745],
    [.9602898564975363,.1012285362903763]]) {
    for (const sign of [-1,1]) visit(half*(2*j+1+sign*node),half*weight);
  }
}

// Reflected electric Green tensor divided by k³ and radiation rates
// divided by 4π k⁴ |p|² for each orientation, p in volume units.
function spectrum(m,beta,N) {
  const M=m*m,U=Math.sqrt((m-1)*(m+1));
  const channel=()=>({reflected:[0,0],upper:0,lower:0,supercritical:0});
  const x=channel(),z=channel();
  // w = cos(theta) in the upper host. Angle-integrated direct+reflected
  // upper radiation and Fresnel transmitted lower radiation.
  integrate(U?Math.asinh(1/U):1,N,(t,W)=>{
    const w=U?U*Math.sinh(t):t,v=Math.hypot(U,w);
    const dw=U?v*W:W,q2=1-w*w;
    const rs=(w-v)/(w+v), rp=(M*w-v)/(M*w+v);
    const ts=2*w/(w+v), tp=2*m*w/(M*w+v);
    const e=phase(beta*w),ie=[-e[1],e[0]];
    x.reflected=add(x.reflected,scale(ie,dw*(rs-w*w*rp)/2));
    z.reflected=add(z.reflected,scale(ie,dw*q2*rp));
    const power=r=>norm(add([1,0],scale(e,r)));
    x.upper+=dw*(power(rs)+w*w*power(-rp))/4;
    z.upper+=dw*q2*power(rp)/2;
    x.lower+=dw*v/w*(ts*ts+w*w*tp*tp)/4;
    z.lower+=dw*v/w*q2*tp*tp/2;
  });
  if (U) {
    // w = i u. The substrate wave still propagates for 0 < u < U.
    integrate(pi/2,N,(t,W)=>{
      const u=U*Math.sin(t),v=U*Math.cos(t),q2=1+u*u;
      const weight=W*v*Math.exp(-beta*u);
      const rs=div([-v,u],[v,u]),rp=div([-v,M*u],[v,M*u]);
      x.reflected=add(x.reflected,scale(add(rs,scale(rp,u*u)),weight/2));
      z.reflected=add(z.reflected,scale(rp,weight*q2));
      const ts2=4*u*u/(v*v+u*u),tp2=4*M*u*u/(v*v+M*M*u*u);
      x.supercritical+=weight*v/u*(ts2+u*u*tp2)/4;
      z.supercritical+=weight*v/u*q2*tp2/2;
    });
    // Both sides evanescent. Real feedback only for two lossless media.
    // u=U cosh(t), stop at beta*u = beta*U + 48.
    integrate(Math.acosh(1+48/(beta*U)),N,(t,W)=>{
      const u=U*Math.cosh(t),v=U*Math.sinh(t);
      const weight=W*v*Math.exp(-beta*u);
      const rs=(u-v)/(u+v),rp=(M*u-v)/(M*u+v);
      x.reflected[0]+=weight*(rs+u*u*rp)/2;
      z.reflected[0]+=weight*(1+u*u)*rp;
    });
  }
  for (const a of [x,z]) a.rate_error=2/3+a.reflected[1]-a.upper-a.lower-a.supercritical;
  return [x,x,z];
}

module.exports=function interfacebody({semiaxes_nm:axes,n,wavelength_nm,background_n:host=1,
    substrate_n,height_nm:h,angle_deg=0,polarization="s",panels=16,quadrature_rtol=1e-6,sphere_order}) {
  const {target,size}=ellipsoid({semiaxes_nm:axes,n,wavelength_nm,background_n:host});
  const k=2*pi*host/wavelength_nm,beta=2*k*h,m=substrate_n/host;
  if (!positive(quadrature_rtol)||!positive(h)||h<=axes[2]||!positive(substrate_n)||m<1||m>8||
      !(beta>=1e-6&&beta<=60)||!Number.isFinite(angle_deg)||angle_deg<0||angle_deg>=90||
      !["s","p"].includes(polarization)||!Number.isInteger(panels)||panels<1||panels>256)
    throw Error("expected separated body, 1 ≤ index ratio ≤ 8, 1e-6 ≤ 2kh ≤ 60 and valid incidence");
  const angle=angle_deg*pi/180,c=Math.cos(angle),s=Math.sin(angle);
  const v=Math.hypot(Math.sqrt((m-1)*(m+1)),c),rs=(c-v)/(c+v),rp=(m*m*c-v)/(m*m*c+v);
  const E=r=>add([1,0],scale(phase(beta*c),r));
  const drive=polarization==="s"?[[0,0],E(rs),[0,0]]:
    [scale(E(-rp),c),[0,0],scale(E(rp),s)];
  const rho=(m*m-1)/(m*m+1);
  const image_nm3_inv=[1,1,2].map(a=>a*rho/(2*h)**3);
  function evaluate(N) {
    const rates=spectrum(m,beta,N);
    const moment_nm3=[],exciting=[],reflected_nm3_inv=[];
    let upper_nm2=0,lower_propagating_nm2=0,supercritical_nm2=0,work_nm2=0,absorption_nm2=0;
    rates.forEach((rate,i)=>{
      const alpha=target.channels[i].moment_nm3;
      const feedback=scale(rate.reflected,k**3);
      const total=add(feedback,[0,2*k**3/3]);
      const field=div(drive[i],sub([1,0],mul(alpha,total)));
      const p=mul(field,alpha);
      const scalePower=4*pi*k**4*norm(p);
      moment_nm3.push(p);
      exciting.push(field);
      reflected_nm3_inv.push(feedback);
      upper_nm2+=scalePower*rate.upper;
      lower_propagating_nm2+=scalePower*rate.lower;
      supercritical_nm2+=scalePower*rate.supercritical;
      work_nm2+=4*pi*k*mul(conj(drive[i]),p)[1];
      absorption_nm2+=target.channels[i].absorption_nm2*norm(field);
    });
    const lower_nm2=lower_propagating_nm2+supercritical_nm2;
    const scattering_nm2=upper_nm2+lower_nm2;
    const balance_error_nm2=work_nm2-scattering_nm2-absorption_nm2;
    return {rates,moment_nm3,exciting,reflected_nm3_inv,upper_nm2,lower_propagating_nm2,
      supercritical_nm2,lower_nm2,work_nm2,absorption_nm2,scattering_nm2,balance_error_nm2};
  }
  const fine=evaluate(2*panels),coarse=evaluate(panels);
  const change={};
  for (const key of ["work_nm2","absorption_nm2","scattering_nm2","upper_nm2",
    "lower_propagating_nm2","supercritical_nm2"]) change[key]=fine[key]-coarse[key];
  change.max_feedback_nm3_inv=Math.max(...fine.reflected_nm3_inv.map((z,i)=>
    Math.hypot(...sub(z,coarse.reflected_nm3_inv[i]))));
  const max_axis_over_height=Math.max(...axes)/h;
  const rate_change=Math.max(...fine.rates.map((a,i)=>{
    const b=coarse.rates[i];
    return Math.max(Math.abs(a.upper-b.upper),Math.abs(a.lower-b.lower),
      Math.abs(a.supercritical-b.supercritical),
      Math.hypot(...sub(a.reflected,b.reflected))/(1+Math.hypot(...a.reflected)));
  }));
  const power_change=Math.max(Math.abs(change.scattering_nm2)/Math.max(Number.MIN_VALUE,fine.scattering_nm2),
    Math.abs(change.absorption_nm2)/Math.max(Number.MIN_VALUE,fine.absorption_nm2));
  const status=Math.max(rate_change,power_change)>quadrature_rtol?"quadrature_unresolved":"computed";
  const diagnostics={panels:2*panels,change,max_axis_over_height,rate_change,power_change,quadrature_rtol,
    gap_nm:h-axes[2],...size};
  const out={status,target,diagnostics,drive,image_nm3_inv,...fine};
  if (![...Object.values(change),max_axis_over_height,rate_change,power_change,
        fine.balance_error_nm2,...fine.rates.map(a=>a.rate_error)].every(Number.isFinite))
    throw Error("unresolved interface response");
  if (sphere_order!==undefined)
    out.sphere_static=sphereStatic(axes,n,host,h,k,rho,drive,sphere_order);
  return out;
};


// Electrostatic image multipoles for a separated sphere. Both regular
// and outgoing coefficients include (-1)^(l-1), putting the near pole
// at positive series weights. Epsilon is relative to the host.
function sphereStatic(axes,n,host,h,k,rho,drive,L) {
  const R=axes[0],D=2*h/R;
  const [u,v]=typeof n==="number"?[n/host,0]:n.map(x=>x/host);
  const eps=[(u-v)*(u+v),2*u*v];
  if (!axes.every(a=>a===R)||!Number.isInteger(L)||L<4||L>128||!(eps[0]>0))
    throw Error("sphere_order needs equal axes, positive real permittivity and order 4 to 128");
  const array=(length,f)=>Array.from({length},(_,i)=>f(i+1));
  const contrast=sub(eps,[1,0]);
  const response=array(L,l=>div(contrast,add(eps,[1+1/l,0])));
  const magnitude=z=>Math.hypot(...z);
  function channel(m,N) {
    // rho C(l+j,j-m) / D^(l+j+1), generated along each row.
    const matrix=array(N,l=>{
      let t=rho*(m?1:l+1)/D**(l+2);
      return array(N,j=>{
        const value=t;
        t*=(l+j+1)/((j+1-m)*D);
        return value;
      });
    });
    let b=array(N,()=>[0,0]),a,residual;
    let iterations=0;
    do {
      a=matrix.map((row,i)=>{
        let x=+(i===0),y=0;
        for (let j=0;j<N;j++) {
          x+=row[j]*b[j][0];
          y+=row[j]*b[j][1];
        }
        return [x,y];
      });
      const next=a.map((z,i)=>mul(z,response[i]));
      residual=Math.max(...next.map((z,i)=>magnitude(sub(z,b[i]))));
      b=next;
      iterations++;
    } while (residual>1e-14&&iterations<512);
    let inside=[0,0],outside=[1,0],loss=0;
    const absorption_by_order_nm2=b.map((z,i)=>{
      const l=i+1,C=m?l*(l+1)/2:1;
      const internal=sub(a[i],z);
      inside=add(inside,scale(internal,m?C:l));
      // Directly sum the exterior potential gradient at the lower pole.
      const image=rho/(D-1)**(l+2);
      outside=add(outside,scale(z,m?C*(image-1):(l+1)*(1+image)));
      const term=4*pi*k*R**3*eps[1]*l*C*norm(internal)/(2*l+1);
      loss+=term;
      return term;
    });
    const alpha_nm3=scale(b[0],R**3);
    const closure=4*pi*k*alpha_nm3[1]-loss;
    const boundary=magnitude(sub(outside,m?inside:mul(eps,inside)));
    return {alpha_nm3,absorption_nm2:loss,absorption_by_order_nm2,
      inside_pole:inside,outside_pole:outside,pole_residual:boundary,
      work_error_nm2:closure,iterations,last_step:residual};
  }
  function compare(m) {
    const fine=channel(m,L),low=channel(m,Math.floor(L/2)),dipole=channel(m,1);
    const relative=(x,y)=>magnitude(sub(x,y))/Math.max(Number.MIN_VALUE,magnitude(x));
    const order_change={moment:relative(fine.alpha_nm3,low.alpha_nm3),
      pole:relative(fine.inside_pole,low.inside_pole),
      absorption:Math.abs(fine.absorption_nm2-low.absorption_nm2)/
        Math.max(Number.MIN_VALUE,fine.absorption_nm2)};
    const iteration_failed=[fine,low,dipole].some(a=>a.last_step>1e-14);
    const metric=Math.max(+iteration_failed,...Object.values(order_change),fine.pole_residual,
      fine.last_step,Math.abs(fine.work_error_nm2)/Math.max(Number.MIN_VALUE,fine.absorption_nm2));
    if (![metric,...fine.alpha_nm3,...fine.inside_pole,...fine.outside_pole].every(Number.isFinite))
      throw Error("unresolved sphere multipoles");
    return {...fine,dipole:{alpha_nm3:dipole.alpha_nm3,absorption_nm2:dipole.absorption_nm2,
        inside_pole:dipole.inside_pole},iteration_failed,order_change,metric};
  }
  const tangent=compare(1),normal=compare(0),channels=[tangent,tangent,normal];
  const moment_nm3=channels.map((v,i)=>mul(v.alpha_nm3,drive[i]));
  const absorption_nm2=channels.reduce((s,x,i)=>s+x.absorption_nm2*norm(drive[i]),0);
  const dipole_absorption_nm2=channels.reduce((s,x,i)=>s+x.dipole.absorption_nm2*norm(drive[i]),0);
  const metric=Math.max(tangent.metric,normal.metric);
  if (![absorption_nm2,dipole_absorption_nm2,...moment_nm3.flat()].every(Number.isFinite))
    throw Error("nonfinite static powers");
  return {order:L,status:metric<=1e-6?"computed":"unresolved",metric,tangent,normal,
    moment_nm3,absorption_nm2,dipole_absorption_nm2};
}
