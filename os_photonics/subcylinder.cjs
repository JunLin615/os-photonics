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
    substrate_n,polarization="TM",gap_nm,angle_deg=0},L,N) {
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
  const theta=angle_deg*pi/180,c=Math.cos(theta),s=Math.sin(theta);
  const reflection=reflect([c,0],[Math.hypot(U,c),0]);
  const plane=harmonics([c,0],-s,L),back=harmonics([-c,0],-s,L);
  const drive=plane.map((a,i)=>add(mul(a,phase(-d*c)),mul(back[i],mul(reflection,phase(d*c)))));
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
  return {order:L,panels:N,min_pivot,upper_nm,ordinary_nm,supercritical_nm,
    scattering_nm,absorption_nm,extinction_nm,balance_error_nm,
    homogeneous:{size_parameter:x,internal_size:body.internal_size,
      scattering_nm:body.scattering_nm,absorption_nm:body.absorption_nm}};
}

const widths=["upper_nm","ordinary_nm","supercritical_nm","scattering_nm",
  "absorption_nm","extinction_nm"];
const difference=(a,b)=>Object.fromEntries(widths.map(key=>[key,a[key]-b[key]]));
const magnitude=row=>Math.max(...Object.values(row).map(Math.abs));

function reference(input,L,N,rtol) {
  const fine=evaluate(input,L,2*N);
  const order_change=difference(fine,evaluate(input,L-3,2*N));
  const panel_change=difference(fine,evaluate(input,L,N));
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
  const result=reference(input,L,N,rtol);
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
