'use strict';

const pupil=require('./pupil.cjs');
const film=require('./film.cjs');
const tau=2*Math.PI, Z0=376.730313;
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale=([a,b],v)=>[a*v,b*v];
const conj=([a,b])=>[a,-b];
const norm=([a,b])=>a*a+b*b;
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const cis=x=>[Math.cos(x),Math.sin(x)];
const sinc=x=>x===0?1:Math.sin(Math.PI*x)/(Math.PI*x);
const vec3=x=>Array.isArray(x)&&x.length===3&&x.every(Number.isFinite);

function axesCheck(axes) {
  if (!Array.isArray(axes) || axes.length!==3 || !axes.every(vec3))
    throw Error('expected three bench axes');
  const [x,y,z]=axes;
  const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
  const cross=array(3,i=>x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3]);
  if (axes.some((a,i)=>axes.some((b,j)=>!(Math.abs(dot(a,b)-(i===j?1:0))<=1e-12)))
      || !(dot(cross,z)>0)) throw Error('expected right handed orthonormal axes');
}

// Integral of exp((a+i b)t), t=0..1, a<=0. Avoid subtraction near zero.
function meanExp(a,b) {
  if (Math.hypot(a,b)<1e-8) return [1+a/2,b/2];
  const e=Math.exp(a);
  const delta=[Math.expm1(a)-2*e*Math.sin(b/2)**2,e*Math.sin(b)];
  return mul(delta,scale([a,-b],1/(a*a+b*b)));
}

// Integrate the product of two waves over fractional depth. Forward
// amplitudes reference the left face and backward ones the right face.
function productMean(A,B) {
  let attenuation=A.sign*A.loss+B.sign*B.loss;
  let phase=A.sign*A.phase-B.sign*B.phase;
  const fromRight=attenuation<0;
  if (fromRight) { attenuation=-attenuation; phase=-phase; }
  const end=w=>((w.sign===1)===fromRight)?1:0;
  const prefactor=scale(cis(end(A)*A.phase-end(B)*B.phase),
    Math.exp(-end(A)*A.loss-end(B)*B.loss));
  const inner=A.E.reduce((sum,v,i)=>add(sum,mul(v,conj(B.E[i]))),[0,0]);
  return mul(inner,mul(prefactor,meanExp(-attenuation,phase)));
}

function spectrum(device,h,w) {
  const {wavelength_nm:lambda,dx_nm,dy_nm,ex,ey}=device;
  const {indices}=film({...device,polarization:'s'});
  const n=indices[0][0], bins=[];
  let total=0;
  const order=(i,m)=>2*i<m?i:i-m;
  for (let j=0;j<h;j++) for (let i=0;i<w;i++) {
    let X=[0,0],Y=[0,0];
    for (let y=0;y<h;y++) for (let x=0;x<w;x++) {
      const wave=cis(-tau*(i*x/w+j*y/h));
      X=add(X,mul(ex[y][x],wave));
      Y=add(Y,mul(ey[y][x],wave));
    }
    const energy=norm(X)+norm(Y);
    total+=energy;
    bins.push({X,Y,energy,k:order(i,w),l:order(j,h)});
  }
  const terms=indices.slice(1,-1).map(()=>[]);
  for (const {X,Y,energy,k,l} of bins) {
    if (energy<=1e-26*total) continue;
    const a=k*lambda/(w*dx_nm), b=l*lambda/(h*dy_nm), r=Math.hypot(a,b);
    const u=r?a/r:1, v=r?b/r:0;
    const angle_deg=Math.asin(r/n)*360/tau;
    const solve=polarization=>film({...device,angle_deg,polarization}).fields;
    const P=solve('p'), S=solve('s');
    const p=scale(add(scale(X,u),scale(Y,v)),1/(w*h));
    const s=scale(add(scale(X,-v),scale(Y,u)),1/(w*h));
    terms.forEach((list,m)=>{
      const q=P[m].q, d=tau*device.layers[m].thickness_nm/lambda;
      for (const sign of [1,-1]) {
        const key=sign===1?'forward_left':'backward_right';
        const ep=mul(p,P[m][key]), es=mul(s,S[m][key]);
        const E=[add(scale(ep,u),scale(es,-v)),add(scale(ep,v),scale(es,u)),
          scale(mul(ep,conj(q)),-sign*r/norm(q))];
        list.push({k,l,E,sign,loss:q[1]*d,phase:q[0]*d});
      }
    });
  }
  return {terms,indices};
}

// Exact rectangular cell averages of the finite Fourier series of |E|².
// Retain all difference orders, including those beyond the input Nyquist.
function integrate(terms,nx,ny,sub,accumulate) {
  const coeff=new Map();
  terms.forEach((A,i)=>{
    for (let j=0;j<=i;j++) {
      const B=terms[j], k=A.k-B.k, l=A.l-B.l;
      const key=k+','+l;
      const phasor=scale(productMean(A,B),i===j?1:2);
      if(accumulate)accumulate(k,l,phasor);
      const value=scale(phasor,sinc(k/nx)*sinc(l/ny));
      const old=coeff.get(key);
      coeff.set(key,{k,l,c:old?add(old.c,value):value});
    }
  });
  const map=array(nx*ny,()=>0);
  const offset=(1-sub)/2;
  for (const {k,l,c} of coeff.values()) {
    const X=array(nx,x=>mul(c,cis(tau*k*(x+offset)/nx)));
    for (let y=0;y<ny;y++) {
      const Y=cis(tau*l*(y+offset)/ny);
      for (let x=0;x<nx;x++) map[y*nx+x]+=X[x][0]*Y[0]-X[x][1]*Y[1];
    }
  }
  return map;
}

// First moments and diagonal linear basis over one periodic rectangle.
// min(u,v) = integral from 0 to 1 of 1[u>=t] 1[v>=t] dt.
function loads(k,l,c,reverse){
  if(reverse)l=-l;
  const a=k?1/(tau*k):0,b=l?1/(tau*l):0;
  const total=!k&&!l?c[0]:0;
  const x=l?0:k?c[1]*a:total/2;
  const y=k?0:l?c[1]*b:total/2;
  const m=k&&l?-c[0]*a*b*(k+l===0?2:1):k||l?
    -c[0]*(a*a+b*b)+c[1]*(a+b)/2:total/3;
  const v=[total-x-y+m,x-m,m,y-m];
  return reverse?v.reverse():v;
}

module.exports=function pupilheat({device,origin_m,axes_bench,source,subdivisions=1,balance_rtol=1e-8,footprints=false,diagonal,receiver_uv,thermal_cut}) {
  if (typeof footprints!=="boolean") throw Error("footprints must be boolean");
  axesCheck(axes_bench);
  if (!vec3(origin_m) || typeof source!=='string' || !source.trim()) throw Error('expected origin and source');
  if (!Number.isInteger(subdivisions) || subdivisions<1 || subdivisions>8 ||
      !Number.isFinite(balance_rtol) || balance_rtol<0) throw Error('invalid subdivisions or tolerance');
  const h=device.ex.length, w=device.ex[0].length;
  if (h>16 || w>16) throw Error('heat integration supports 1..16 samples per axis');
  const ref=pupil(device);
  const {terms,indices}=spectrum(device,h,w);
  const nx=w*subdivisions, ny=h*subdivisions;
  const dx=device.dx_nm*1e-9/subdivisions, dy=device.dy_nm*1e-9/subdivisions;
  if(diagonal!==undefined&&!["02","13"].includes(diagonal))throw Error("Use diagonal 02 or 13");
  if(receiver_uv!==undefined&&diagonal)throw Error('Choose one receiver');
  const mesh=receiver_uv===undefined?null:require('./triorder.cjs')(receiver_uv);
  const hot=thermal_cut===undefined?null:require('./thermalcut.cjs')(receiver_uv,thermal_cut);
  const nodal=array(mesh?.vertices.length??4,()=>0),layer_nodal_W=[];
  const mixed=mesh?array(mesh.edge_ids.length,()=>0):null;
  const power_W=array(nx*ny,()=>0);
  const layer_maps_W=[], layer_error_W=[];
  let clipped_W=0, depth=0;
  const layer_power_W=terms.map((list,m)=>{
    const [n,k]=indices[m+1], d=device.layers[m].thickness_nm;
    depth+=d*1e-9;
    // Dissipated density k0 Im(epsilon_r) |E|²/(2 Z0) times volume.
    const factor=tau*d/device.wavelength_nm*n*k/Z0*dx*dy;
    const row=array(nodal.length,()=>0);
    const edges=mesh?array(mixed.length,()=>0):null;
    const collect=(mesh||diagonal)?(k,l,z)=>{
      const c=mul(z,cis(-Math.PI*(k/w+l/h)));
      if(hot)hot.apply(k,l,c,factor*nx*ny);
      if(mesh)return mesh.apply(k,l,c,row,edges);
      loads(k,l,c,diagonal==="13").forEach((v,i)=>{row[i]+=v;});
    }:null;
    const map=factor?integrate(list,nx,ny,subdivisions,collect):array(nx*ny,()=>0);
    let sum=0;
    map.forEach((value,i)=>{
      const raw=value*factor;
      if (raw<0) clipped_W-=raw;
      map[i]=Math.max(0,raw);
      sum+=map[i];
      power_W[i]+=map[i];
    });
    if(mesh||diagonal){
      row.forEach((v,i)=>{
        const raw=v*factor*nx*ny;
        if(raw<0)clipped_W-=raw;
        nodal[i]+=row[i]=Math.max(0,raw);
      });
      if(mesh)edges.forEach((v,i)=>{
        const raw=v*factor*nx*ny;
        if(raw<0)clipped_W-=raw;
        mixed[i]+=Math.max(0,raw);
      });
      layer_nodal_W.push(row);
    }
    layer_maps_W.push(map);
    layer_error_W.push(sum-ref.input_power_w*ref.layer_A[m]);
    return sum;
  });
  const total_W=power_W.reduce((a,b)=>a+b,0);
  const balance_error_W=total_W-ref.input_power_w*ref.A;
  const error=layer_error_W.reduce((s,v)=>s+Math.abs(v),clipped_W);
  if (!(Number.isFinite(total_W) && error<=balance_rtol*ref.input_power_w &&
        Math.abs(ref.balance_error)<=balance_rtol && Number.isFinite(depth)))
    throw Error('heat and normal-flux absorption disagree or are unresolved');

  const [X,Y]=axes_bench;
  const points_m=power_W.map((_,i)=>{
    const x=(i%nx+(1-subdivisions)/2)*dx;
    const y=(Math.floor(i/nx)+(1-subdivisions)/2)*dy;
    const point=origin_m.map((v,j)=>v+x*X[j]+y*Y[j]);
    if (!vec3(point)) throw Error('unresolved position');
    return point;
  });
  const centroid_m=total_W?origin_m.map((v,j)=>v+power_W.reduce((s,p,i)=>
    s+(points_m[i][j]-v)*(p/total_W),0)):null;
  if (centroid_m && !vec3(centroid_m)) throw Error('unresolved centroid');
  const heat={frame:'bench',source,points_m,power_W,total_W};
  if (footprints) heat.cell_edges_m=[X.map(v=>v*dx),Y.map(v=>v*dy)];
  const extra={};
  if(mesh||diagonal){
    const corners=mesh?.vertices??[[0,0],[1,0],[1,1],[0,1]];
    const nodes_m=corners.map(([u,v])=>origin_m.map((p,j)=>
      p+(u*w-.5)*device.dx_nm*1e-9*X[j]+(v*h-.5)*device.dy_nm*1e-9*Y[j]));
    const triangles=mesh?.triangles??(diagonal==="02"?[[0,2,1],[0,3,2]]:[[0,3,1],[1,3,2]]);
    const sum=nodal.reduce((a,b)=>a+b,0);
    const covered_area=mesh?.area??1;
    const complete=covered_area>=1-1e-12;
    if(!nodes_m.every(vec3)||!((complete?Math.abs(sum-total_W):sum-total_W)<=balance_rtol*ref.input_power_w))
      throw Error("Unresolved continuous nodal projection");
    const center=sum?origin_m.map((v,j)=>v+nodal.reduce((s,p,i)=>
      s+(nodes_m[i][j]-v)*(p/sum),0)):null;
    const moments={};
    if(mesh){
      const diagonal_W=nodal.slice();
      moments.edge_products_W=mesh.edge_ids.map(([i,j],k)=>{
        diagonal_W[i]-=mixed[k];diagonal_W[j]-=mixed[k];
        return [i,j,mixed[k]];
      });
      if(!diagonal_W.every(v=>v>=-balance_rtol*ref.input_power_w))throw Error("Unresolved quadratic moments");
      moments.diagonal_W=diagonal_W;
    }
    if(hot)extra.thermal_cut=hot.result(sum,balance_rtol*ref.input_power_w);
    extra.continuous={...moments,nodes_m,triangles,nodal_power_W:nodal,layer_nodal_W,
      centroid_m:center,covered_area,mapped_W:sum,status:complete?'mapped':'incomplete',
      unmapped_W:complete?0:Math.max(0,total_W-sum),balance_error_W:complete?sum-total_W:null};
  }
  return {heat,centroid_m,...extra,
    shape:[ny,nx],layer_maps_W,layer_power_W,layer_error_W,balance_error_W,
    input_power_w:ref.input_power_w,layer_A:ref.layer_A,
    diagnostics:{...ref.diagnostics,clipped_W,cell_radius_m:Math.hypot(dx,dy)/2,
      max_projection_m:depth}};
};
module.exports.axesCheck=axesCheck;
