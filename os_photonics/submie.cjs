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
const one=[1,0];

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


// Electric then magnetic channels. At normal incidence azimuthal
// order |m|=1 suffices. Continue pi_l, tau_l to evanescent directions.
function basis(w,L) {
  const s=[],p=[];
  let prev=zero(),a=one;
  for (let l=1;l<=L;l++) {
    const wa=mul(w,a);
    const b=sub(scale(wa,l),scale(prev,l+1));
    s.push(a,b); p.push(b,a);
    const next=scale(sub(scale(wa,2*l+1),scale(prev,l+1)),1/l);
    prev=a; a=next;
  }
  return {s,p};
}

function evaluate(free,k,m,d,L,N) {
  const M=m*m,U=Math.sqrt((m-1)*(m+1)),R=(1-m)/(1+m);
  const n=2*L,x=free.size_parameter;
  const A=array(n,i=>array(n,j=>[+(i===j),0]));
  const modes=[],weights=[],drive=[];
  let size=1;
  for (const {l,a,b,electric_loss,magnetic_loss} of free.terms.slice(0,L)) {
    size*=x/(2*l+1);
    const c=(2*l+1)/(l*(l+1));
    for (const magnetic of [false,true]) {
      const sign=(l+Number(magnetic))%2?1:-1;
      modes.push({l,magnetic,sign,response:magnetic?b:a,
        loss:magnetic?magnetic_loss:electric_loss,c});
      weights.push(size);
      drive.push(add(one,scale(phase(2*d),sign*R)));
    }
  }
  const rays=[],nodes=quadrature(8);
  function integrate(end,panels,visit) {
    const h=end/(2*panels);
    for (let i=0;i<panels;i++) for (const {mu,weight} of nodes)
      visit((2*i+1+mu)*h,weight*h);
  }
  function sample(w,v,W,kind) {
    const rs=divide(sub(w,v),add(w,v)),rp=divide(sub(scale(w,M),v),add(scale(w,M),v));
    const path=scale(phase(2*d*w[0]),Math.exp(-2*d*w[1]));
    const B=basis(w,L);
    if (kind!=="tail") {
      const ts=divide(scale(w,2),add(w,v)),tp=divide(scale(w,2*m),add(scale(w,M),v));
      rays.push({B,rs,rp,path,ts,tp,upper:kind==="host"?W:0,
        lower:W*v[0]/(w[0]+w[1])*(kind==="host"?1:path[0])});
    }
    if (!U) return;
    // Integrate from i∞ to 0 to 1. Projection onto a reflected regular
    // channel uses angular parity at -w. The bilinear form has no
    // conjugation, including on the evanescent branch.
    const weight=mul(path,kind==="host"?[W,0]:[0,-W]);
    for (let i=0;i<n;i++) {
      const {l,sign}=modes[i];
      const f=scale(weight,sign*weights[i]/(l*(l+1)));
      const S=mul(mul(f,rs),B.s[i]),P=mul(mul(f,rp),B.p[i]);
      for (let j=0;j<n;j++) {
        const projection=sub(mul(S,B.s[j]),mul(P,B.p[j]));
        A[i][j]=add(A[i][j],scale(mul(projection,modes[j].response),modes[j].c/weights[j]));
      }
    }
  }
  integrate(U?Math.asinh(1/U):1,N,(t,W)=>{
    const w=U?U*Math.sinh(t):t,v=Math.hypot(U,w);
    sample([w,0],[v,0],W*(U?v:1),"host");
  });
  if (U) {
    integrate(pi/2,N,(a,W)=>{
      const u=U*Math.sin(a),v=U*Math.cos(a);
      sample([0,u],[v,0],W*v,"supercritical");
    });
    integrate(Math.acosh(1+(6*L+48)/(2*d*U)),3*N,(t,W)=>{
      const u=U*Math.cosh(t),v=U*Math.sinh(t);
      sample([0,u],[0,v],W*v,"tail");
    });
  }
  const electric=[divide(drive[0],A[0][0])];
  const {incident,min_pivot}=solve(A,drive.map((z,i)=>scale(z,weights[i])));
  function powers(local) {
    let absorption_nm2=0,work_nm2=0,upper_nm2=0,ordinary_nm2=0,supercritical_nm2=0;
    const absorption_by_mode_nm2=[];
    const coeff=local.map((z,i)=>{
      const {l,response,c,loss}=modes[i],unit=2*pi*(2*l+1)/k**2;
      const outgoing=mul(response,z);
      const term=unit*loss*abs2(z);
      absorption_by_mode_nm2.push(term);
      absorption_nm2+=term;
      work_nm2+=unit*mul(conj(drive[i]),outgoing)[0];
      return scale(outgoing,c);
    });
    for (const {B,rs,rp,path,ts,tp,upper,lower} of rays) {
      let S=zero(),P=zero(),Su=zero(),Pu=zero();
      coeff.forEach((z,j)=>{
        const s=mul(z,B.s[j]),p=mul(z,B.p[j]);
        S=add(S,s); P=add(P,p);
        if (upper) {
          Su=add(Su,scale(s,modes[j].sign));
          Pu=sub(Pu,scale(p,modes[j].sign));
        }
      });
      const transmitted=pi*lower*(abs2(mul(ts,S))+abs2(mul(tp,P)))/k**2;
      if (upper) {
        ordinary_nm2+=transmitted;
        upper_nm2+=pi*upper*(abs2(add(Su,mul(path,mul(rs,S))))+
          abs2(add(Pu,mul(path,mul(rp,P)))))/k**2;
      } else supercritical_nm2+=transmitted;
    }
    const scattering_nm2=upper_nm2+ordinary_nm2+supercritical_nm2;
    return {upper_nm2,ordinary_nm2,supercritical_nm2,scattering_nm2,absorption_nm2,
      work_nm2,balance_error_nm2:work_nm2-absorption_nm2-scattering_nm2,
      absorption_by_mode_nm2,electric_dipole_drive:local[0]};
  }
  return {...powers(incident.map((z,i)=>scale(z,1/weights[i]))),min_pivot,
    electric_dipole:powers(electric),single_pass:powers(drive)};
}

const keys=["upper_nm2","ordinary_nm2","supercritical_nm2","scattering_nm2","absorption_nm2","work_nm2"];
const difference=(a,b)=>Object.fromEntries(keys.map(key=>[key,a[key]-b[key]]));
const magnitude=row=>Math.max(...Object.values(row).map(Math.abs));

module.exports=function submie(input) {
  const {wavelength_nm,radius_nm:R,n,background_n:host=1,substrate_n:g,height_nm:h,
    order:L=10,panels:N=4,rtol=1e-5,angle_deg=0}=input;
  const k=2*pi*host/wavelength_nm,m=g/host,d=k*h;
  if (!positive(h)||h<=R||!positive(g)||m<1||m>4||d>12||angle_deg!==0||
      !Number.isInteger(L)||L<4||L>14||!Number.isInteger(N)||N<1||N>16||
      !positive(rtol)||rtol>=1) throw Error("invalid separation, normal incidence or controls");
  const free=mie({wavelength_nm,radius_nm:R,n,background_n:host,max_order:L});
  if (!(free.size_parameter>=.001&&free.size_parameter<=4))
    throw Error("require .001 ≤ kR ≤ 4");
  const run=(order,panels)=>evaluate(free,k,m,d,order,panels);
  const fine=run(L,2*N),coarse=run(L,N),reduced=run(L-2,2*N);
  const delta=(a,b)=>Math.max(magnitude(difference(a,b)),
    magnitude(difference(a.single_pass,b.single_pass)),
    magnitude(difference(a.electric_dipole,b.electric_dipole)));
  const scalePower=Math.max(fine.scattering_nm2+fine.absorption_nm2,Number.MIN_VALUE);
  const order_change_nm2=delta(fine,reduced),panel_change_nm2=delta(fine,coarse);
  const relative_change=key=>Math.max(...[reduced,coarse].map(row=>
    Math.abs(row[key]-fine[key])/Math.max(Number.MIN_VALUE,Math.abs(fine[key]))));
  const scattering_change=relative_change("scattering_nm2");
  const absorption_change=relative_change("absorption_nm2");
  const metric=Math.max(scattering_change,absorption_change,
    Math.max(order_change_nm2,panel_change_nm2,Math.abs(fine.balance_error_nm2),
      Math.abs(fine.electric_dipole.balance_error_nm2))/scalePower);
  if (![metric,...fine.absorption_by_mode_nm2].every(Number.isFinite))
    throw Error("nonfinite interface response");
  const {scattering_nm2,absorption_nm2,extinction_nm2,size_parameter}=free;
  return {...fine,status:metric<=rtol?"computed":"unresolved",
    free:{scattering_nm2,absorption_nm2,extinction_nm2,size_parameter},
    feedback_change:difference(fine,fine.single_pass),
    beyond_electric_dipole:difference(fine,fine.electric_dipole),
    diagnostics:{order:L,panels:2*N,rtol,metric,order_change_nm2,panel_change_nm2,scattering_change,absorption_change}};
};
