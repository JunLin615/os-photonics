'use strict';

const guide2d=require('./guide2d.cjs');
const Z0=376.730313668;
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const power=([a,b])=>a*a+b*b;
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const scale=([a,b],s)=>[a*s,b*s];
const one=[1,0];
const zero=[0,0];

module.exports=function guideheat(input) {
  const {wavelength_nm,polarization,spacing_nm:h,dz_nm:d,index_grid:g,k_grid:loss,
    side='left',order=0,source}=input;
  const nx=g?.[0]?.length,nz=g?.length;
  if (typeof source!=='string' || !source.trim() || !Array.isArray(loss) ||
      loss.length!==nz || !loss.every((row,l)=>Array.isArray(row) && row.length===nx &&
        row.every(x=>Number.isFinite(x) && x>=0 && (l>0 && l<nz-1 || x===0))))
    throw new TypeError('need source and nonnegative extinction grid with lossless end planes');

  let eps,faces,links;
  function material({k,te}) {
    eps=g.map((row,l)=>row.map((n,i)=>[n*n-loss[l][i]**2,2*n*loss[l][i]]));
    // q_face = harmonic mean of inverse epsilon on the two half cells.
    function face(a,b) {
      if (te) return one;
      const [x,y]=add(a,b), norm=x*x+y*y;
      if (!(norm>0 && Number.isFinite(norm))) throw new RangeError('unresolved face coefficient');
      return [2*x/norm,-2*y/norm];
    }
    links=array(nz-1,l=>eps[l].map((e,i)=>face(e,eps[l+1][i])));
    faces=eps.map(row=>array(nx+1,i=>i===0 ? scale(face(row[0],row[0]),2) :
      i===nx ? scale(face(row[nx-1],row[nx-1]),2) : face(row[i-1],row[i])));
    const matrix=eps.map((row,l)=>row.map((e,i)=>{
      const a=scale(faces[l][i],(d/h)**2), b=scale(faces[l][i+1],(d/h)**2);
      const diag=sub(scale(te ? e : one,(k*d)**2),add(a,b));
      return array(nx,j=>j===i ? diag : j===i-1 ? a : j===i+1 ? b : zero);
    }));
    return {links,matrix};
  }
  const {field,basis,columns,incident_index,nearest_threshold}=guide2d.loaded({
    wavelength_nm,polarization,spacing_nm:h,dz_nm:d,index_grid:g,side,order},material);
  const outgoing=columns[incident_index];
  let R=0,T=0;
  outgoing.forEach((z,i)=>{
    if (basis[i].side===side) R+=power(z);
    else T+=power(z);
  });
  const te=polarization==='TE', k=2*Math.PI/wavelength_nm;
  const measure=h*1e-9*(te?1/Z0:Z0)/(2*k*d);
  const heat_W_m=g.map(row=>row.map(()=>0));
  const quarters=input.exchange===undefined ? null : array(2*nz,()=>array(2*nx,()=>0));
  function addLoss(l,i,watts,axis,side) {
    heat_W_m[l][i]+=watts;
    if (!quarters) return;
    for (let z=0;z<2;z++) for (let x=0;x<2;x++) {
      if (axis==='x' && x!==side || axis==='z' && z!==side) continue;
      quarters[2*l+z][2*i+x]+=watts/(te?4:2);
    }
  }
  if (te) {
    field.forEach((row,l)=>row.forEach((z,i)=>{
      addLoss(l,i,measure*(k*d)**2*eps[l][i][1]*power(z));
    }));
  } else {
    // Each side receives Im(epsilon) times the squared common electric
    // field on its own half-cell. Exterior walls have only a single half.
    for (let l=0;l<nz;l++) {
      for (let i=0;i<=nx;i++) {
        const jump=sub(field[l][i] ?? zero,field[l][i-1] ?? zero);
        const half=0.5*measure*(d/h)**2*power(faces[l][i])*power(jump);
        if (i) addLoss(l,i-1,half*eps[l][i-1][1],'x',1);
        if (i<nx) addLoss(l,i,half*eps[l][i][1],'x',0);
      }
      if (l+1<nz) for (let i=0;i<nx;i++) {
        const jump=sub(field[l+1][i],field[l][i]);
        const half=0.5*measure*power(links[l][i])*power(jump);
        addLoss(l,i,half*eps[l][i][1],'z',1);
        addLoss(l+1,i,half*eps[l+1][i][1],'z',0);
      }
    }
  }
  const heat_W_m3=heat_W_m.map(row=>row.map(p=>p/(h*d*1e-18)));
  const A=heat_W_m.flat().reduce((a,b)=>a+b,0);
  if (![R,T,A,...heat_W_m3.flat()].every(Number.isFinite)) throw new RangeError('unresolved heat or flux');
  let exchange;
  if (quarters) {
    const {length_y_m:L,incident_W:P,reference_m}=input.exchange;
    if (![L,P].every(v=>Number.isFinite(v)&&v>0) || !Array.isArray(reference_m) ||
        reference_m.length!==3 || !reference_m.every(Number.isFinite))
      throw new RangeError('Expected positive incident_W, length_y_m and a bench reference_m');
    const [x,y,z]=reference_m;
    const spacing_m=[h*0.5e-9,L,d*0.5e-9];
    const origin_m=[x-nx*spacing_m[0],y-L/2,z-spacing_m[2]];
    const shape=[2*nx,1,2*nz];
    const volume=spacing_m.reduce((a,b)=>a*b);
    const watts=quarters.flat().map(v=>v*P);
    const generation_W_m3=watts.map(v=>v/volume);
    const total_W=watts.reduce((a,b)=>a+b,0);
    const residual_W=P*(1-R-T)-total_W;
    if (![volume,total_W,residual_W,...generation_W_m3].every(Number.isFinite) ||
        !(volume>0) || Math.abs(residual_W)>1e-8*P ||
        origin_m.some((v,i)=>!Number.isFinite(v) || !(v+spacing_m[i]/2>v) ||
          !Number.isFinite(v+shape[i]*spacing_m[i])))
      throw new RangeError('Unresolved guide grid or power');
    exchange={source,incident_W:P,total_W,residual_W,
      grid:{frame:'bench',origin_m,spacing_m,shape,generation_W_m3}};
  }
  return {exchange,method:'complex-index-finite-guide',source,wavelength_nm,polarization,spacing_nm:h,dz_nm:d,
    side,order,input_W_m:1,R,T,A,balance_error:1-R-T-A,heat_W_m,heat_W_m3,nearest_threshold,
    x_nm:array(nx,i=>(i-(nx-1)/2)*h),z_nm:array(nz,i=>i*d),
    basis,incident_index,outgoing,field};
};
