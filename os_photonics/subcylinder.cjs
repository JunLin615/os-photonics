"use strict";
const cylinder=require("./cylinder.cjs");
const substrate=require("./substrate2d.cjs");
const integrate=substrate.integrate;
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
const minusI=[0,-1],one=[1,0];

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


// e^(i l theta) for l=-L..L. Use the opposite sign of sin theta
// for negative orders to avoid dividing by a small evanescent factor.
function harmonics(w,q,L) {
  const v=array(2*L+1,zero);
  v[L]=one;
  for (const sign of [-1,1]) {
    const z=add(w,[0,sign*q]);
    for (let j=1;j<=L;j++) v[L+sign*j]=mul(v[L+sign*(j-1)],z);
  }
  return v;
}

function evaluate({wavelength_nm,radius_nm:R,n,background_n:host=1,
    substrate_n,polarization="TM",gap_nm,angle_deg=0},L,N,illumination) {
  const k=2*pi*host/wavelength_nm,x=k*R,d=k*(R+gap_nm),tm=polarization==="TM";
  const m=substrate_n/host,M=m*m,U=Math.sqrt((m-1)*(m+1));
  if (!(x>=.005&&x<=3&&d<=10)) throw Error("require .005 ≤ kR ≤ 3 and k center depth ≤ 10");
  const body=cylinder({wavelength_nm,radius_nm:R,n,background_n:host,angle_deg,
    polarization,max_order:L,directions:2*L+2});
  const reflect=(w,v)=>divide(sub(scale(w,tm?M:1),v),add(scale(w,tm?M:1),v));
  const dim=2*L+1,K=array(4*L+1,zero);
  const waves=[];
  // Reflection operator for a cylinder centered at z=-d/k. K depends
  // on the sum of azimuthal orders, with a row parity applied below.
  function ray(p,w,v,weight,upper,lower) {
    const r=reflect(w,v);
    const path=scale(phase(d*w[0]),Math.exp(-d*w[1]));
    const factor=scale(mul(mul(path,path),mul(r,weight)),1/pi);
    for (const sign of [-1,1]) {
      const q=p*sign;
      if (U) harmonics(w,q,2*L).forEach((h,j)=>{K[j]=add(K[j],mul(h,factor))});
      if (lower) waves.push({q,w,v,path,r,upper,lower});
    }
  }
  integrate(pi/2,N,(a,W)=>{
    const w=Math.cos(a),v=Math.hypot(w,U);
    ray(Math.sin(a),[w,0],[v,0],[W,0],W,W*w/v);
  });
  if (U) {
    integrate(pi/2,N,(a,W)=>{
      const u=U*Math.sin(a),v=U*Math.cos(a),q=Math.hypot(1,u);
      ray(q,[0,u],[v,0],[0,-W*v/q],0,W*u/q);
    });
    // Im(w) = U cosh t. Resolve polynomial growth through degree 2L.
    integrate(Math.acosh(1+(6*L+44)/(2*d*U)),4*N,(t,W)=>{
      const u=U*Math.cosh(t),v=U*Math.sinh(t),q=Math.hypot(1,u);
      ray(q,[0,u],[0,v],[0,-W*v/q],0,0);
    });
  }
  function excitation(theta) {
    const c=Math.cos(theta),s=Math.sin(theta);
    const reflection=reflect([c,0],[Math.hypot(U,c),0]);
    const plane=harmonics([c,0],-s,L),back=harmonics([-c,0],-s,L);
    return plane.map((a,i)=>add(mul(a,phase(-d*c)),mul(back[i],mul(reflection,phase(d*c)))));
  }
  const drive=illumination?illumination(excitation,dim):excitation(angle_deg*pi/180);
  // Regular cylindrical amplitudes scale by (kR/2)^|l| / |l|!.
  const factors=[1];
  for (let j=1;j<=L;j++) factors.push(factors[j-1]*x/(2*j));
  const weights=drive.map((_,i)=>factors[Math.abs(i-L)]);
  const response=drive.map((_,i)=>body.orders[Math.abs(i-L)].a);
  const A=array(dim,i=>array(dim,j=>{
    const ratio=(Math.abs(i-L)%2?-1:1)*weights[i]/weights[j];
    return sub(i===j?one:zero(),scale(mul(K[i+j],response[j]),ratio));
  }));
  const {incident,min_pivot}=solve(A,drive.map((a,i)=>scale(a,weights[i])));
  const local=incident.map((a,i)=>scale(a,1/weights[i]));
  const out=local.map((a,i)=>mul(a,response[i]));
  let absorption_nm=0,extinction_nm=0;
  for (let i=0;i<dim;i++) {
    const l=Math.abs(i-L);
    absorption_nm+=abs2(local[i])*body.orders[l].absorption_nm/(l?2:1);
    extinction_nm-=4/k*mul(conj(drive[i]),out[i])[0];
  }
  const angular=(w,q)=>scale(mul(minusI,harmonics(w,q,L).reduce(
    (a,b,i)=>add(a,mul(b,out[i])),zero())),4);
  let upper_nm=0,ordinary_nm=0,supercritical_nm=0;
  for (const {q,w,v,path,r,upper,lower} of waves) {
    const down=mul(path,angular(w,q));
    const transmit=divide(scale(v,tm?2*m:2),add(v,scale(w,tm?M:1)));
    const power=lower*abs2(mul(transmit,down))/(8*pi*k);
    if (upper) {
      const direct=mul(conj(path),angular(scale(w,-1),q));
      upper_nm+=upper*abs2(add(direct,mul(r,down)))/(8*pi*k);
      ordinary_nm+=power;
    } else supercritical_nm+=power;
  }
  const scattering_nm=upper_nm+ordinary_nm+supercritical_nm;
  const balance_error_nm=extinction_nm-scattering_nm-absorption_nm;
  // Flux-normalized far-field amplitudes at signed angle from the
  // outward normal of either side. Phase origin at the interface.
  function amplitude(side,a) {
    const top=side==="upper",q=Math.sin(a)*(top?1:m);
    const v=top?Math.hypot(U,Math.cos(a)):m*Math.cos(a);
    const w=top||!U?[Math.cos(a),0]:Math.abs(q)<=1?
      [Math.sqrt(1-q*q),0]:[0,Math.sqrt(q*q-1)];
    const path=scale(phase(d*w[0]),Math.exp(-d*w[1]));
    const down=mul(path,angular(w,q));
    if (top) return add(mul(conj(path),angular(scale(w,-1),q)),
      mul(reflect(w,[v,0]),down));
    return mul(divide([v*(tm?2*m:2),0],add([v,0],scale(w,tm?M:1))),down);
  }
  return {amplitude,order:L,panels:N,min_pivot,upper_nm,ordinary_nm,supercritical_nm,
    scattering_nm,absorption_nm,extinction_nm,balance_error_nm,
    homogeneous:{size_parameter:x,internal_size:body.internal_size,
      scattering_nm:body.scattering_nm,absorption_nm:body.absorption_nm}};
}

const widths=["upper_nm","ordinary_nm","supercritical_nm","scattering_nm",
  "absorption_nm","extinction_nm"];
const difference=(a,b)=>Object.fromEntries(widths.map(key=>[key,a[key]-b[key]]));
const magnitude=row=>Math.max(...Object.values(row).map(Math.abs));

function reference(input,L,N,rtol,rays) {
  const {amplitude,...fine}=evaluate(input,L,2*N);
  const reduced=evaluate(input,L-3,2*N),coarse=evaluate(input,L,N);
  if (rays) rays.push(amplitude,reduced.amplitude,coarse.amplitude);
  const order_change=difference(fine,reduced);
  const panel_change=difference(fine,coarse);
  const scalePower=Math.max(Number.MIN_VALUE,Math.abs(fine.extinction_nm),
    fine.scattering_nm+Math.abs(fine.absorption_nm));
  const metric=Math.max(magnitude(order_change),magnitude(panel_change),
    Math.abs(fine.balance_error_nm),-fine.absorption_nm)/scalePower;
  if (!Number.isFinite(metric)) throw Error("unresolved cylindrical response");
  return {...fine,status:metric<=rtol?"computed":"unresolved",
    diagnostics:{order_change,panel_change,metric,rtol}};
}

module.exports=function subcylinder(input) {
  const {wavelength_nm,radius_nm:R,n,background_n:host=1,substrate_n:glass,
    angle_deg=0,polarization="TM",gap_nm:g,order:L=12,panels:N=6,rtol=1e-5,
    diameter_cells:d,tm_cell="point",grid_panels=8}=input;
  if (![wavelength_nm,R,host,glass,rtol].every(positive)||rtol>=1||glass<host||glass>4*host||
      !Number.isFinite(g)||g<0||!Number.isFinite(angle_deg)||Math.abs(angle_deg)>=90||
      !Number.isInteger(L)||L<5||L>20||!Number.isInteger(N)||N<1||N>32)
    throw Error("invalid substrate, incidence, gap or numerical controls");
  if (input.beam!==undefined) return lineBeam(input,L,N,rtol);
  const rays=[];
  const result=reference(input,L,N,rtol,rays);
  if (input.collection!==undefined) {
    const otherRays=[];
    const other=reference({...input,polarization:polarization==="TM"?"TE":"TM"},L,N,rtol,otherRays);
    const pair=[[result,rays],[other,otherRays]];
    if (polarization==="TE") pair.reverse();
    result.collection=collect(input,...pair,N,rtol);
  }
  result.substrate_shift={scattering_nm:result.scattering_nm-result.homogeneous.scattering_nm,
    absorption_nm:result.absorption_nm-result.homogeneous.absorption_nm};
  if (d===undefined) return result;
  if (!Number.isInteger(d)||d<2||d>11) throw Error("expected 2 to 11 cells across diameter");
  const pitch_nm=2*R/d;
  let count=0;
  const indices=array(d,j=>array(d,i=>{
    if ((2*i+1-d)**2+(2*j+1-d)**2>d*d) return host;
    count++;
    return n;
  }));
  const solved=substrate({indices,pitch_nm,wavelength_nm,background_n:host,
    substrate_n:glass,polarization,angle_deg,gap_nm:g,tm_cell,panels:grid_panels,rtol});
  // Same area as the rasterized body and the same surface gap.
  const area=count*pitch_nm**2,radius_nm=Math.sqrt(area/pi);
  const ratio=radius_nm/R;
  const supported=result.homogeneous.size_parameter*ratio<=3&&
    result.homogeneous.size_parameter*ratio>=.005&&result.homogeneous.internal_size*ratio<=10&&
    result.homogeneous.internal_size*ratio>=1e-5&&
    2*pi*host*(radius_nm+g)/wavelength_nm<=10;
  const matched=supported?reference({...input,radius_nm},L,N,rtol):{status:"outside_range"};
  const grid={diameter_cells:d,pitch_nm,count,area_error_nm2:area-pi*R**2,
    matched_radius_nm:radius_nm,matched_status:matched.status,
    status:solved.status,diagnostics:solved.diagnostics,balance_error_nm:solved.balance_error_nm};
  for (const name of widths) grid[name]=solved[name];
  if (result.status==="computed"&&grid.status==="computed") {
    grid.total_bias=difference(grid,result);
    if (matched.status==="computed") {
      grid.area_shift=difference(matched,result);
      grid.remainder=difference(grid,matched);
    }
  }
  result.grid=grid;
  return result;
};


function collect({wavelength_nm,background_n:host=1,substrate_n:glass,collection},
    [p,P],[s,S],N,rtol) {
  if (!collection||typeof collection!=="object") throw Error("invalid collection");
  const {side="substrate",na,inner_na=0,stokes=[1,0,0,0],angles_deg=[],
    irradiance_W_m2,length_y_m}=collection;
  const top=side==="upper",index=top?host:glass;
  if ((!top&&side!=="substrate")||!positive(na)||na>index||
      !Number.isFinite(inner_na)||inner_na<0||inner_na>=na||
      !Array.isArray(angles_deg)||angles_deg.length>512||
      angles_deg.some(x=>!Number.isFinite(x)||Math.abs(x)>=90)||
      !Array.isArray(stokes)||stokes.length!==4||!stokes.every(Number.isFinite)||
      stokes[0]!==1||Math.hypot(...stokes.slice(1))>1+1e-14)
    throw Error("invalid collection side, NA, angles or incident Stokes");
  const watts=irradiance_W_m2!==undefined||length_y_m!==undefined;
  if (watts&&(!positive(irradiance_W_m2)||!positive(length_y_m)))
    throw Error("expected positive irradiance and y length");
  const unit=watts?1e-9*irradiance_W_m2*length_y_m:0;
  const factor=wavelength_nm/(16*pi*pi*host);
  const [,Q,U,V]=stokes;
  const total_nm=((1+Q)*p.scattering_nm+(1-Q)*s.scattering_nm)/2;
  function at(a,j) {
    const fp=P[j](side,a),fs=S[j](side,a);
    const I=abs2(fp)*(1+Q)/2,J=abs2(fs)*(1-Q)/2;
    const [u,v]=mul(mul(conj(fp),fs),[U,V]);
    return [I+J,I-J,u,v].map(x=>x*factor);
  }
  // Split at the critical angle. A smooth endpoint map resolves the
  // square-root cusp on both sides in physical observation angle.
  function sector(lo,hi,j,panels) {
    const sum=[0,0,0,0];
    if (hi<=lo) return sum;
    const start=Math.asin(lo/index),span=Math.asin(hi/index)-start;
    integrate(pi/2,panels,(t,w)=>{
      const a=start+span*Math.sin(t)**2;
      for (const sign of [-1,1]) at(sign*a,j).forEach((x,i)=>{
        sum[i]+=x*span*Math.sin(2*t)*w;
      });
    });
    return sum;
  }
  function channels(j,panels) {
    return [sector(inner_na,Math.min(na,host),j,panels),
      sector(Math.max(inner_na,host),na,j,panels)];
  }
  const fine=channels(0,2*N),[ordinary,supercritical]=fine;
  const stokes_nm=ordinary.map((x,i)=>x+supercritical[i]),width_nm=stokes_nm[0];
  const diff=(a,b)=>Math.max(...a.map((x,i)=>Math.abs(x-b[i])));
  const error=coarse=>diff(fine.flat(),coarse.flat());
  const order_error_nm=error(channels(1,2*N));
  const panel_error_nm=error(channels(2,2*N));
  const aperture_error_nm=error(channels(0,N));
  const rays=angles_deg.map(angle_deg=>{
    const a=angle_deg*pi/180;
    const y=at(a,0),error_nm_per_rad=Math.max(diff(y,at(a,1)),diff(y,at(a,2)));
    return {angle_deg,stokes_nm_per_rad:y,error_nm_per_rad,
      ...(watts?{power_W_per_rad:y[0]*unit}:{})};
  });
  const rayError=Math.max(0,...rays.map(r=>r.error_nm_per_rad));
  const rayPeak=Math.max(0,...rays.map(r=>r.stokes_nm_per_rad[0]));
  const metric=Math.max(Math.max(order_error_nm,panel_error_nm,aperture_error_nm)/
    Math.max(width_nm,Number.MIN_VALUE),rayError/Math.max(rayPeak,Number.MIN_VALUE));
  if (![metric,...stokes_nm,width_nm*unit,rayPeak*unit].every(Number.isFinite))
    throw Error("unresolved aperture response");
  const passed=p.status==="computed"&&s.status==="computed"&&metric<=rtol;
  return {side,na,inner_na,stokes,stokes_nm,width_nm,total_nm,
    fraction:total_nm>0?width_nm/total_nm:null,ordinary_nm:ordinary[0],
    supercritical_nm:supercritical[0],rays,status:passed?"computed":"unresolved",
    ...(watts?{irradiance_W_m2,length_y_m,power_W:width_nm*unit}:{}),
    diagnostics:{tm:p.status,te:s.status,order_error_nm,panel_error_nm,
      aperture_error_nm,metric,rtol}};
}


// Open, hard-edged angular fan. Integrate the complex incident drive
// before solving for the induced currents, including their feedback.
function lineBeam(input,L,N,rtol) {
  const {beam,wavelength_nm,background_n:h=1,substrate_n:g,
    polarization="TM",angle_deg=0,collection,diameter_cells}=input;
  if (!beam||angle_deg!==0||collection!==undefined||diameter_cells!==undefined)
    throw Error("beam requires normal axis without collection or grid");
  const {illumination_na:b,side="substrate",inner_na:lo=0,na:hi,
    focus_x_nm:X=0,focus_z_nm:Z=0,incident_W_per_m:power}=beam;
  const top=side==="upper",m=g/h,tm=polarization==="TM",k=2*pi*h/wavelength_nm;
  if (!(positive(b)&&b/h>=1e-6&&b/h<=.999&&positive(hi)&&hi<=(top?h:g)&&Number.isFinite(lo)&&
      lo>=0&&lo<hi&&(top||side==="substrate")&&[X,Z].every(Number.isFinite)&&
      k*Math.hypot(X,Z)<=24&&positive(power))) throw Error("invalid beam or aperture");
  const half=Math.asin(b/h),span=2*half;
  const pump=a=>phase(-k*(X*Math.sin(a)+Z*Math.cos(a)));
  function solveBeam(order,panels) {
    return evaluate(input,order,panels,(excite,dim)=>{
      const sum=array(dim,zero);
      integrate(span,panels,(t,w)=>{
        const a=t-half,weight=scale(pump(a),w/span);
        excite(a).forEach((x,i)=>{sum[i]=add(sum[i],mul(x,weight))});
      });
      return sum;
    });
  }
  // Unit incident power. The outgoing Hankel field contributes iF/(4π)
  // in angular density before normalization. Transmitted background
  // includes the incident-to-observation angle Jacobian v/w.
  function integrateBeam(solution,panels) {
    const packed=()=>({background:0,scattered:0,interference:0,total:0});
    const accepted=packed(),upper=packed(),substrate=packed();
    for (const face of ["upper","substrate"]) {
      const up=face==="upper",index=up?h:g;
      const edges=[...new Set([0,b,h,index,...(face===side?[lo,hi]:[])])].sort((x,y)=>x-y);
      for (let i=1;i<edges.length;i++) {
        const left=edges[i-1],right=edges[i];
        const start=Math.asin(left/index),width=Math.asin(right/index)-start;
        const bins=[up?upper:substrate];
        if (face===side&&left>=lo&&right<=hi) bins.push(accepted);
        integrate(pi/2,panels,(t,W)=>{
          const da=width*Math.sin(2*t)*W;
          for (const sign of [-1,1]) {
            const a=sign*(start+width*Math.sin(t)**2);
            const scattered=mul([0,Math.sqrt(span)/(4*pi)],solution.amplitude(face,a));
            let base=zero();
            if (right<=b) {
              const q=index*Math.sin(a)/h,w=Math.sqrt(1-q*q),v=Math.sqrt(m*m-q*q);
              const c=tm?m*m*w:w;
              const factor=up?(c-v)/(c+v):2*v*(tm?m:1)/(v+c);
              base=scale(pump(Math.asin(q)),factor/Math.sqrt(span));
            }
            for (const bin of bins) {
              bin.background+=da*abs2(base);
              bin.scattered+=da*abs2(scattered);
              bin.interference+=2*da*mul(conj(base),scattered)[0];
              bin.total+=da*abs2(add(base,scattered));
            }
          }
        });
      }
    }
    const norm=k*span/(2*pi);
    const absorbed=solution.absorption_nm*norm,extinct=solution.extinction_nm*norm;
    const errors={empty:upper.background+substrate.background-1,
      scattering:upper.scattered+substrate.scattered-solution.scattering_nm*norm,
      interference:upper.interference+substrate.interference+extinct,
      balance:upper.total+substrate.total+absorbed-1};
    return {accepted,upper,substrate,absorbed,extinct,errors};
  }
  const full=solveBeam(L,2*N),fine=integrateBeam(full,2*N);
  const {accepted,upper,substrate,absorbed,extinct,errors}=fine;
  function change(alt) {
    const deltas=[alt.absorbed-absorbed,alt.extinct-extinct];
    for (const name of ["accepted","upper","substrate"])
      for (const key of Object.keys(accepted)) deltas.push(alt[name][key]-fine[name][key]);
    return Math.max(...deltas.map(Math.abs));
  }
  const order_error=change(integrateBeam(solveBeam(L-3,2*N),2*N));
  const excitation_and_feedback_error=change(integrateBeam(solveBeam(L,N),2*N));
  const aperture_error=change(integrateBeam(full,N));
  const metric=Math.max(magnitude(errors),order_error,excitation_and_feedback_error,
    aperture_error,-absorbed,Math.abs(full.balance_error_nm*k*span/(2*pi)));
  const net=accepted.scattered+accepted.interference;
  const missed_scattering=upper.scattered+substrate.scattered-accepted.scattered;
  const accepted_W_per_m=Object.fromEntries(Object.entries({...accepted,net})
    .map(([key,value])=>[key,power*value]));
  if (![metric,...Object.values(accepted_W_per_m)].every(Number.isFinite))
    throw Error("unresolved beam calculation");
  return {status:metric<=rtol?"computed":"unresolved",polarization,beam,
    accepted:{...accepted,net},accepted_W_per_m,upper,substrate,
    absorbed,extinct,missed_scattering,diagnostics:{order:L,panels:2*N,rtol,
      metric,errors,order_error,excitation_and_feedback_error,aperture_error}};
}
