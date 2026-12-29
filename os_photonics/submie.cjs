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

function evaluate(free,k,m,d,L,N,pupil,capture) {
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
  function powers(local,observe=true) {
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
      absorption_by_mode_nm2,electric_dipole_drive:local[0],
      ...(pupil&&observe?{collection:collect(pupil,k,m,d,coeff,N,integrate)}:{})};
  }
  const local=incident.map((z,i)=>scale(z,1/weights[i]));
  if (capture) capture.push(local);
  return {...powers(local),min_pivot,
    electric_dipole:powers(electric),single_pass:powers(drive,false)};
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
  const pupil=input.collection===undefined?null:aperture(input.collection,host,g);
  const capture=input.heat===undefined?null:[];
  const run=(order,panels)=>evaluate(free,k,m,d,order,panels,pupil,capture);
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
  if (pupil) {
    for (const [a,b,c] of [[fine,reduced,coarse],
        [fine.electric_dipole,reduced.electric_dipole,coarse.electric_dipole]]) {
      const obs=a.collection;
      const difference=row=>Math.max(...obs.stokes_nm2.map((v,i)=>
        Math.abs(v-row.collection.stokes_nm2[i])),...["s_nm2","p_nm2","selected_nm2",
          "ordinary_nm2","supercritical_nm2"].map(key=>Math.abs(obs[key]-row.collection[key])));
      const order_error_nm2=difference(b),panel_error_nm2=difference(c);
      const error=Math.max(order_error_nm2,panel_error_nm2)/Math.max(Number.MIN_VALUE,obs.collected_nm2);
      if (!Number.isFinite(error)) throw Error("nonfinite aperture response");
      obs.fraction=a.scattering_nm2>0?obs.collected_nm2/a.scattering_nm2:null;
      obs.status=Math.max(metric,error)<=rtol?"computed":"unresolved";
      obs.diagnostics={order_error_nm2,panel_error_nm2,relative:error};
    }
  }
  const {scattering_nm2,absorption_nm2,extinction_nm2,size_parameter}=free;
  return {...fine,status:metric<=rtol?"computed":"unresolved",
    ...(capture?{heat:heat(input.heat,n,host,k,R,h,capture,fine.absorption_nm2,metric,rtol)}:{}),
    free:{scattering_nm2,absorption_nm2,extinction_nm2,size_parameter},
    feedback_change:difference(fine,fine.single_pass),
    beyond_electric_dipole:difference(fine,fine.electric_dipole),
    diagnostics:{order:L,panels:2*N,rtol,metric,order_change_nm2,panel_change_nm2,scattering_change,absorption_change}};
};


function aperture(request,host,glass) {
  if (!request) throw Error("invalid collection");
  const {side="substrate",na,inner_na=0,stokes=[1,0,0,0],analyzer}=request;
  const top=side==="upper";
  if ((!top&&side!=="substrate")||!positive(na)||na>(top?host:glass)||
      !Number.isFinite(inner_na)||inner_na<0||inner_na>=na||
      !Array.isArray(stokes)||stokes.length!==4||stokes[0]!==1||
      !stokes.every(Number.isFinite)||Math.hypot(...stokes.slice(1))>1+1e-14||
      (analyzer!==undefined&&(!Array.isArray(analyzer)||analyzer.length!==3||
        !analyzer.every(Number.isFinite)||Math.abs(Math.hypot(...analyzer)-1)>1e-14)))
    throw Error("invalid pupil, normalized incident Stokes or analyzer direction");
  return {side,na,inner_na,stokes,analyzer,host};
}

// Integrate directly in the receiving medium's longitudinal wave number
// divided by host k. At the critical circle, multiplying the Fresnel
// field by v/w analytically removes the apparent 1/w singularity.
function collect({side,na,inner_na,stokes,analyzer,host},k,m,d,coeff,N,integrate) {
  const top=side==="upper",U=Math.sqrt((m-1)*(m+1));
  const low=inner_na/host,high=na/host,index=top?1:m;
  let s_nm2=0,p_nm2=0,same=0,opposite=0;
  function band(lo,hi,evanescent) {
    if (!(hi>lo)) return 0;
    const a=Math.sqrt((index-hi)*(index+hi)),b=Math.sqrt((index-lo)*(index+lo));
    const width=(hi-lo)*(hi+lo)/(a+b);
    let total=0;
    integrate(pi/2,N,(u,W)=>{
      const z=a+width*Math.sin(u)**2,v=top?Math.hypot(z,U):z;
      const w=top?[z,0]:evanescent?[0,Math.sqrt(Math.max(0,(U-z)*(U+z)))]:
        [Math.sqrt(Math.max(0,(z-U)*(z+U))),0];
      const B=basis(w,Math.ceil(coeff.length/2));
      let S=zero(),P=zero(),Su=zero(),Pu=zero();
      coeff.forEach((c,j)=>{
        const s=mul(c,B.s[j]),p=mul(c,B.p[j]);
        S=add(S,s); P=add(P,p);
        if (top) {
          const sign=[1,-1,-1,1][j%4];
          Su=add(Su,scale(s,sign));
          Pu=sub(Pu,scale(p,sign));
        }
      });
      if (top) {
        const path=phase(2*d*z),rs=(z-v)/(z+v),rp=(m*m*z-v)/(m*m*z+v);
        S=add(Su,scale(mul(path,S),rs));
        // Rotate the upward ray to +z keeping its azimuthal direction.
        P=scale(add(Pu,scale(mul(path,P),rp)),-1);
      } else {
        const decay=Math.exp(-d*w[1]);
        S=mul(S,divide([2*v*decay,0],add([v,0],w)));
        P=mul(P,divide([2*m*v*decay,0],add([v,0],scale(w,m*m))));
      }
      const weight=pi*W*width*Math.sin(2*u)/k**2;
      s_nm2+=weight*abs2(S);
      p_nm2+=weight*abs2(P);
      total+=weight*(abs2(S)+abs2(P));
      // Exact azimuthal average of R(phi) diag(P,S) R(-phi).
      same+=weight*abs2(add(P,S))/2;
      opposite+=weight*abs2(sub(P,S))/2;
    });
    return total;
  }
  const ordinary_nm2=band(low,Math.min(1,high),false);
  const supercritical_nm2=band(Math.max(1,low),high,true);
  const collected_nm2=ordinary_nm2+supercritical_nm2;
  const [,Q,U45,V]=stokes;
  const stokes_nm2=[collected_nm2,same*Q,same*U45,(same-opposite)*V];
  // Avoid subtracting two large powers in a nearly crossed analyzer.
  const selected_nm2=analyzer?(same*(1+analyzer[0]*Q+analyzer[1]*U45+analyzer[2]*V)+
    opposite*(1-analyzer[2]*V))/2:collected_nm2;
  return {side,na,inner_na,stokes,analyzer:analyzer??null,stokes_nm2,
    s_nm2,p_nm2,ordinary_nm2,supercritical_nm2,collected_nm2,selected_nm2};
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

// Restore the phase of each regular drive, then match tangential E,H
// at the surface as in dimer. The Wronskian numerator is i/x².
function inside(local,x,m) {
  const L=local.length/2;
  const {psi,chi}=mie.external(x,L),inner=regular(scale(m,x),L);
  const hankel=l=>[psi[l]/x,-chi[l]/x];
  const I=[0,1],num=[0,1/(x*x)];
  let rotation=one;
  return inner.map(({j,D},i)=>{
    const l=i+1,h=hankel(l),d=sub(hankel(l-1),scale(h,l/x));
    const c=scale(rotation,(2*l+1)/(l*(l+1)));
    rotation=mul(rotation,I);
    const e=sub(mul(mul(m,j),d),mul(D,h));
    const b=sub(mul(j,d),mul(mul(m,D),h));
    return {electric:mul(mul(c,local[2*i]),divide(num,e)),
      magnetic:mul(mul(mul(c,I),local[2*i+1]),divide(num,b))};
  });
}

function heat(request,index,host,k,R,h,capture,modal,sourceError,rtol) {
  const {source,irradiance_W_m2:I,nodes=8}=request??{};
  const m=scale(typeof index==="number"?[index,0]:index,1/host);
  const size=k*R*Math.hypot(...m);
  if(typeof source!=="string"||!source.trim()||!positive(I)||
      !Number.isInteger(nodes)||nodes<2||nodes>16||size<.001||size>6)
    throw Error("heat needs source, positive irradiance, 2–16 nodes and internal size .001–6");
  const loss=2*k*m[0]*m[1];
  function integrate(local,N) {
    const coeff=inside(local,k*R,m);
    const grid=quadrature(N),rings=[];
    let total=0,first=0,second=0,facing=0;
    for (const r of grid) {
      const radius_nm=R*(1+r.mu)/2;
      const radial=regular(scale(m,k*radius_nm),coeff.length);
      for(const side of [-1,1]) for(const t of grid) {
        const mu=side*(1+t.mu)/2,s=Math.sqrt(1-mu*mu);
        const z_nm=h-radius_nm*mu,offset=-radius_nm*mu;
        const volume_nm3=pi*R*radius_nm**2*r.weight*t.weight/2;
        let Er=zero(),Et=zero(),Ep=zero(),p=1,prev=0;
        coeff.forEach(({electric,magnetic},i)=>{
          const l=i+1,tau=l*mu*p-(l+1)*prev;
          const {j,D,radial:f}=radial[i];
          const B=mul(j,magnetic),A=mul(D,electric);
          Er=add(Er,scale(mul(f,electric),s*p));
          Et=add(Et,add(scale(A,tau),scale(B,p)));
          Ep=add(Ep,add(scale(A,p),scale(B,tau)));
          const next=((2*l+1)*mu*p-(l+1)*prev)/l;
          prev=p;
          p=next;
        });
        // Full azimuth mean for any unit transverse input.
        const density=loss*(abs2(Er)+abs2(Et)+abs2(Ep))/2;
        const absorption_nm2=volume_nm3*density;
        total+=absorption_nm2;
        first+=offset*absorption_nm2;
        second+=offset**2*absorption_nm2;
        if(side>0) facing+=absorption_nm2;
        rings.push({radius_nm,mu,z_nm,volume_nm3,absorption_nm2,
          power_W:I*1e-18*absorption_nm2,mean_density_W_m3:I*1e9*density});
      }
    }
    return {rings,absorption_nm2:total,first_nm3:first,second_nm4:second,
      facing_nm2:facing,upper_nm2:total-facing,power_W:I*1e-18*total,
      centroid_z_nm:total?h+first/total:null};
  }
  const [full,coarse,reduced]=capture;
  const fine=integrate(full,2*nodes);
  function delta(row) {
    return Math.max(Math.abs(row.absorption_nm2-fine.absorption_nm2),
      Math.abs(row.first_nm3-fine.first_nm3)/R,Math.abs(row.second_nm4-fine.second_nm4)/R**2,
      Math.abs(row.facing_nm2-fine.facing_nm2),Math.abs(row.upper_nm2-fine.upper_nm2));
  }
  const panel=integrate(coarse,2*nodes),order=integrate(reduced,2*nodes);
  const volume_change_nm2=delta(integrate(full,nodes));
  const order_change_nm2=delta(order),panel_change_nm2=delta(panel);
  const modal_error_nm2=fine.absorption_nm2-modal;
  const local_change_nm2=Math.max(...[panel,order].map(row=>row.rings.reduce((sum,ring,i)=>
    sum+Math.abs(ring.absorption_nm2-fine.rings[i].absorption_nm2),0)));
  const metric=Math.max(volume_change_nm2,order_change_nm2,panel_change_nm2,
    Math.abs(modal_error_nm2))/Math.max(Number.MIN_VALUE,modal);
  const local_metric=local_change_nm2/Math.max(Number.MIN_VALUE,modal);
  if(![metric,local_metric,fine.power_W,...fine.rings.map(r=>r.mean_density_W_m3)].every(Number.isFinite))
    throw Error("unresolved volume absorption");
  const status=Math.max(metric,sourceError)<=rtol?"computed":"unresolved";
  return {...fine,source,irradiance_W_m2:I,status,
    ring_status:status==="computed"&&local_metric<=rtol?"computed":"unresolved",
    diagnostics:{nodes:2*nodes,modal_error_nm2,order_change_nm2,panel_change_nm2,
      volume_change_nm2,local_change_nm2,metric,local_metric}};
}
