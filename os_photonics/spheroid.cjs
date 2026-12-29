"use strict";
const ellipsoid=require("./ellipsoid.cjs");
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
function quadrature(n) {
  return array(n,i => {
    let x = Math.cos(pi*(i+0.75)/(n+0.5))
    for (let j=0; j<30; j++) {
      let P = 1, prev = 0
      for (let l=1; l<=n; l++) {
        const next = ((2*l-1)*x*P-(l-1)*prev)/l
        prev = P
        P = next
      }
      const derivative = n*(prev-x*P)/(1-x*x)
      if (Math.abs(P/derivative)<2e-15) {
        return {mu:x,weight:2/((1-x*x)*derivative**2)}
      }
      x -= P/derivative
    }
    throw new RangeError('Angular quadrature did not converge')
  })
}

function divide(a,b) {
  return scale(mul(a,conj(b)),1/abs2(b))
}

// Complex columns interleaved as real and imaginary parts.
function inner(a,b) {
  let x = 0, y = 0
  for (let i=0; i<a.length; i+=2) {
    x += a[i]*b[i]+a[i+1]*b[i+1]
    y += a[i]*b[i+1]-a[i+1]*b[i]
  }
  return [x,y]
}

function axpy(y,[a,b],x) {
  for (let i=0; i<y.length; i+=2) {
    y[i] += a*x[i]-b*x[i+1]
    y[i+1] += b*x[i]+a*x[i+1]
  }
}


// Column-scaled modified Gram-Schmidt with reorthogonalization.
function solve(cols,rhs) {
  const R=[],y=[],length=[];
  let min_pivot=1;
  cols.forEach((v,i)=>{
    const d=Math.sqrt(inner(v,v)[0]);
    length.push(d);
    for (let j=0;j<v.length;j++) v[j]/=d;
    const r=array(i,()=>[0,0]);
    for (let pass=0;pass<2;pass++) for (let j=0;j<i;j++) {
      const z=inner(cols[j],v);
      axpy(v,scale(z,-1),cols[j]);
      r[j]=add(r[j],z);
    }
    const pivot=Math.sqrt(inner(v,v)[0]);
    if (!(pivot>1e-10)) throw Error("unresolved spherical-wave basis");
    min_pivot=Math.min(min_pivot,pivot);
    for (let j=0;j<v.length;j++) v[j]/=pivot;
    R.push([...r,[pivot,0]]);
    y.push(inner(v,rhs));
  });
  for (let i=y.length-1;i>=0;i--) {
    for (let j=i+1;j<y.length;j++) y[i]=sub(y[i],mul(R[j][i],y[j]));
    y[i]=scale(y[i],1/R[i][i][0]);
  }
  return {coeff:y.map((z,i)=>scale(z,1/length[i])),min_pivot};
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

// Four tangential equations per polar sample. The azimuthal factors are
// cos φ, sin φ, sin φ, cos φ for E_t, -E_phi, H_t, H_phi, respectively.
// Magnetic fields include the host impedance. Columns per order are
// exterior M_o, N_e followed by minus the two interior regular waves.
function boundary(a,c,k,m,L,mu) {
  const s=Math.sqrt(1-mu*mu),R=1/Math.hypot(s/a,mu/c);
  const slope=s*mu*R*R*(1/(c*c)-1/(a*a)),length=Math.hypot(1,slope);
  const tx=(mu+slope*s)/length,area=R*R*length;
  const x=k*R,z=scale(m,x),inc=phase(x*mu);
  const incoming=[scale(inc,tx),inc,scale(inc,tx),inc],cols=[];
  let h0=scale(mul(minusI,phase(x)),1/x),h=mul(h0,[1/x,-1]),lead=one;
  angular(mu,L,(l,p,t)=>{
    function waves(f,D,r,index,sign) {
      const M=scale(f,p/length),B=scale(f,t);
      const N=scale(add(scale(D,t),scale(divide(f,r),slope*l*(l+1)*s*p)),1/length);
      const A=scale(D,p);
      const H=v=>mul(mul(minusI,index),v);
      cols.push([M,B,H(N),H(A)].map(v=>scale(v,sign)),
        [N,A,H(M),H(B)].map((v,i)=>scale(v,i<2?sign:-sign)));
    }
    waves(h,sub(h0,scale(h,l/x)),[x,0],one,1);
    const next=sub(scale(h,(2*l+1)/x),h0);
    h0=h; h=next;
    // Spherical j_l and (z j_l)'/z by their convergent series.
    lead=scale(mul(lead,z),1/(2*l+1));
    let f=lead,d=scale(lead,l+1),term=lead;
    for (let j=1;j<=32;j++) {
      term=scale(mul(term,mul(z,z)),-1/(2*j*(2*l+2*j+1)));
      f=add(f,term);
      d=add(d,scale(term,l+1+2*j));
      if (abs2(term)<1e-36*abs2(lead)) break;
    }
    waves(f,divide(d,z),z,m,-1);
  });
  return {cols,incoming,area};
}

function amplitude(coeff,mu) {
  let S1=[0,0],S2=[0,0],factor=one;
  angular(mu,coeff.length/4,(l,p,t)=>{
    // h_l^(1) ~ (-i)^(l+1) exp(ikr)/(kr), F = i S/k.
    factor=mul(factor,minusI);
    const B=mul(factor,coeff[4*l-4]),A=mul(factor,mul(I,coeff[4*l-3]));
    S1=sub(S1,add(scale(B,t),scale(A,p)));
    S2=sub(S2,add(scale(B,p),scale(A,t)));
  });
  return {S1,S2};
}

function evaluate(a,c,k,m,L,nodes) {
  if (m[0]===1&&m[1]===0) return {coeff:[],min_pivot:null,boundary_relative_l2:0,
    nodes:0,order:0,scattering_nm2:0,absorption_nm2:0,extinction_nm2:0,
    balance_error_nm2:0,forward:[0,0]};
  const columns=array(4*L,()=>new Float64Array(8*nodes));
  const rhs=new Float64Array(8*nodes);
  quadrature(nodes).forEach(({mu,weight},j)=>{
    const {cols,incoming,area}=boundary(a,c,k,m,L,mu);
    const w=Math.sqrt(area*weight);
    incoming.forEach((v,i)=>rhs.set(scale(v,-w),8*j+2*i));
    cols.forEach((col,b)=>col.forEach((v,i)=>columns[b].set(scale(v,w),8*j+2*i)));
  });
  const {coeff,min_pivot}=solve(columns,rhs);
  let residual=0,reference=0,absorption_nm2=0,scattering_nm2=0;
  // Off-grid boundary trace, independent internal Poynting flux and
  // integrated exterior far field. No subtraction to recover absorption.
  for (const {mu,weight} of quadrature(2*nodes+1)) {
    const {cols,incoming,area}=boundary(a,c,k,m,L,mu);
    const inside=array(4,()=>[0,0]),outside=incoming.slice();
    cols.forEach((col,b)=>col.forEach((v,i)=>{
      const term=mul(coeff[b],v);
      if (b%4<2) outside[i]=add(outside[i],term);
      else inside[i]=sub(inside[i],term);
    }));
    for (let i=0;i<4;i++) {
      residual+=weight*area*abs2(sub(outside[i],inside[i]));
      reference+=weight*area*abs2(incoming[i]);
    }
    const [E,F,H,G]=inside;
    absorption_nm2-=pi*weight*area*(mul(E,conj(G))[0]+mul(F,conj(H))[0]);
    const {S1,S2}=amplitude(coeff,mu);
    scattering_nm2+=pi*weight*(abs2(S1)+abs2(S2))/(k*k);
  }
  const forward=amplitude(coeff,1).S2;
  const extinction_nm2=4*pi*forward[0]/(k*k);
  const balance_error_nm2=extinction_nm2-absorption_nm2-scattering_nm2;
  return {coeff,min_pivot,boundary_relative_l2:Math.sqrt(residual/reference),
    nodes,order:L,scattering_nm2,absorption_nm2,extinction_nm2,balance_error_nm2,forward};
}

module.exports=function spheroid({equatorial_nm:a,polar_nm:c,n,wavelength_nm,background_n:host=1,
    angles_deg=[0,90,180],order:L=12,diameter_cells,rtol=1e-3}) {
  const index=typeof n==="number"?[n,0]:n;
  if (![a,c,wavelength_nm,host,rtol].every(positive)||!Array.isArray(index)||index.length!==2||
      !positive(index[0])||!Number.isFinite(index[1])||index[1]<0||
      !Array.isArray(angles_deg)||angles_deg.length>1024||!angles_deg.every(v=>Number.isFinite(v)&&v>=0&&v<=180)||
      !Number.isInteger(L)||L<4||L>26) throw Error("invalid spheroid input");
  const k=2*pi*host/wavelength_nm,m=scale(index,1/host);
  const size=k*Math.max(a,c),internal_size=size*Math.hypot(...m);
  if (!(size>=.01&&size<=5&&internal_size>=.001&&internal_size<=6&&Math.max(a/c,c/a)<=1.5))
    throw Error("outside spheroidal expansion range");
  const fine=evaluate(a,c,k,m,L,2*L+4);
  const lower=evaluate(a,c,k,m,L-2,2*L+4);
  const sparse=evaluate(a,c,k,m,L,L+4);
  const cross=["scattering_nm2","absorption_nm2","extinction_nm2"];
  const powerScale=Math.max(fine.scattering_nm2+Math.abs(fine.absorption_nm2),
    Math.abs(fine.extinction_nm2),Number.MIN_VALUE);
  function change(other) {
    let error=0;
    for (const {mu,weight} of quadrature(L+1)) {
      const A=amplitude(fine.coeff,mu),B=amplitude(other.coeff,mu);
      error+=pi*weight*(abs2(sub(A.S1,B.S1))+abs2(sub(A.S2,B.S2)))/(k*k);
    }
    const delta=Object.fromEntries(cross.map(key=>[key,fine[key]-other[key]]));
    return {...delta,reference_order:other.order,reference_nodes:other.nodes,
      power_relative:Math.max(...Object.values(delta).map(Math.abs))/powerScale,
      field_relative_l2:Math.sqrt(error/Math.max(fine.scattering_nm2,Number.MIN_VALUE))};
  }
  const order_change=change(lower),sampling_change=change(sparse);
  const metric=Math.max(fine.boundary_relative_l2,Math.abs(fine.balance_error_nm2)/powerScale,
    -fine.absorption_nm2/powerScale,order_change.power_relative,sampling_change.power_relative,
    order_change.field_relative_l2,sampling_change.field_relative_l2);
  if (!Number.isFinite(metric)) throw Error("unresolved boundary solution");
  const {coeff,...result}=fine;
  const angular=angles_deg.map(angle_deg=>{
    const {S1,S2}=amplitude(coeff,Math.cos(angle_deg*pi/180));
    return {angle_deg,S1,S2,differential_nm2_sr:(abs2(S1)+abs2(S2))/(2*k*k)};
  });
  const status=metric>rtol?"unresolved":"computed";
  const output={status,method:coeff.length?"vector spherical waves":"matched host",size,internal_size,...result,angular,diagnostics:{
    order_change,sampling_change,metric,rtol}};
  if (diameter_cells!==undefined) {
    // Reuse the ellipsoid center mask and its +z, x-polarized voxel run.
    // The other axes of the static benchmark are not optical references.
    const grid=ellipsoid({semiaxes_nm:[a,a,c],n,wavelength_nm,background_n:host,diameter_cells});
    const row=grid.runs?.[0];
    const voxel={status:row?.status??grid.status,diameter_cells,cells:grid.device?.cells.length??0,
      volume_error_nm3:grid.geometry?.volume_error_nm3,pitch_nm:grid.device?.pitch_nm};
    if (row) Object.assign(voxel,{residual:row.residual,balance_error_nm2:row.balance_error_nm2});
    if (row?.status==="converged") {
      for (const key of cross) voxel[key]=row[key];
      if (status==="computed") voxel.difference=Object.fromEntries(
        cross.map(key=>[key,row[key]-fine[key]]));
    }
    output.voxel=voxel;
  }
  return output;
};
