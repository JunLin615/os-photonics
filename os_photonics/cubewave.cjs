'use strict'

const {quadrature}=require("./voxeliter.cjs")
const add = ([a,b],[c,d]) => [a+c,b+d]
const sub = ([a,b],[c,d]) => [a-c,b-d]
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const scale = ([a,b],s) => [a*s,b*s]
const abs2 = ([a,b]) => a*a+b*b
const phasor = t => [Math.cos(t), Math.sin(t)]
const array = (n,fn) => Array.from({length:n}, (_,i) => fn(i))
const pi = Math.PI

function check(test, message) {
  if (!test) throw new RangeError(message)
}

function epsilon(n) {
  if (Number.isFinite(n)) n = [n,0]
  check(Array.isArray(n) && n.length===2 && n.every(Number.isFinite) &&
    n[0]>0 && n[1]>=0, 'Index must be passive n or [n,k] with n>0 and k>=0')
  return mul(n,n)
}

const vector = v => Array.isArray(v) && v.length===3 && v.every(Number.isFinite)
const dot = (a,b) => a.reduce((sum,x,i) => sum+x*b[i],0)
const projection = (u,v) => u.reduce((sum,x,i) => add(sum,scale(v[i],x)),[0,0])
const norm2 = v => v.reduce((sum,x) => sum+abs2(x),0)
const conj = ([x,y]) => [x,-y]

function incident(direction,polarization) {
  check(vector(direction) && Math.abs(Math.hypot(...direction)-1)<1e-12,
    'Expected a real unit propagation direction')
  check(Array.isArray(polarization) && polarization.length===3, 'Expected electric xyz vector')
  const E = polarization.map(v => {
    if (Number.isFinite(v)) return [v,0]
    check(Array.isArray(v) && v.length===2 && v.every(Number.isFinite),'Invalid complex field')
    return v
  })
  const norm = Math.sqrt(norm2(E))
  check(Number.isFinite(norm) && norm>0, 'Expected nonzero polarization')
  const unit = E.map(x => scale(x,1/norm))
  check(abs2(projection(direction,unit))<1e-24, 'Polarization must be transverse')
  return unit
}

const one=[1,0];
const zero=()=>[0,0];
const divide=(a,b)=>scale(mul(a,conj(b)),1/abs2(b));
const sinc=x=>x?Math.sin(x)/x:1;
const form=(t,u)=>u.reduce((s,v)=>s*sinc(t*v/2),1);

function solve(A,b) {
  const n=A.length;
  let min_pivot=Infinity;
  for (let i=0;i<n;i++) {
    let p=i;
    for (let j=i+1;j<n;j++) if (abs2(A[j][i])>abs2(A[p][i])) p=j;
    [A[i],A[p]]=[A[p],A[i]];
    [b[i],b[p]]=[b[p],b[i]];
    min_pivot=Math.min(min_pivot,Math.sqrt(abs2(A[i][i])));
    if (!(min_pivot>1e-11)) throw Error("singular cube system");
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
  return {field:b,min_pivot};
}

// Project (t² I + Hessian) exp(i t r)/r against the unit cube
// autocorrelation. Shift derivatives onto the tent by parts, including
// its distributional second derivative at -1,0,1. All remaining
// singularities are scalar 1/r, at a corner of a sub-box.
// A block depends only on normalized geometry and quadrature, including
// the basis phase. Keep a bounded process-local LRU for polarization and
// material sweeps. No fields, indices or mutable caller arrays are stored.
const geometry=new Map();
function block(offset,t,nodes,q) {
  const key=JSON.stringify([offset,t,nodes.length,q]);
  let result=geometry.get(key);
  if(result) geometry.delete(key);
  else result=integrateBlock(offset,t,nodes,q);
  geometry.set(key,result);
  if(geometry.size>512) geometry.delete(geometry.keys().next().value);
  return result;
}

function integrateBlock(offset,t,nodes,q) {
  const G=array(9,zero);
  const [x,y,z]=offset;
  const radial=(r,w,s=0)=>[Math.cos(t*r-s)*w/r,Math.sin(t*r-s)*w/r];
  for (const i of [-1,1]) for (const j of [-1,1]) for (const k of [-1,1]) {
    const origin=[x+i===0?1:0,y+j===0?1:0,z+k===0?1:0];
    const singular=x+i*origin[0]===0&&y+j*origin[1]===0&&z+k*origin[2]===0;
    function volume(a,b,c,W) {
      const h=x+i*a,g=y+j*b,f=z+k*c;
      const v=radial(Math.sqrt(h*h+g*g+f*f),W,q?i*a*q[0]+j*b*q[1]+k*c*q[2]:0);
      const re=v[0],im=v[1];
      if(q) {
        // Apply the Hessian to T(u) exp(-i q·u). The three diagonal
        // tent delta terms are accumulated separately on faces below.
        const T=(1-a)*(1-b)*(1-c);
        const grad=[-i*(1-b)*(1-c),-j*(1-a)*(1-c),-k*(1-a)*(1-b)];
        const cross=[0,i*j*(1-c),i*k*(1-b),0,0,j*k*(1-a)];
        for(let l=0;l<3;l++) for(let m=l;m<3;m++) {
          const real=(l===m?t*t*T:cross[l*3+m])-q[l]*q[m]*T;
          const imag=-q[l]*grad[m]-q[m]*grad[l];
          const z=G[l*3+m];
          z[0]+=re*real-im*imag;
          z[1]+=re*imag+im*real;
        }
        return;
      }
      const diag=t*t*(1-a)*(1-b)*(1-c);
      const xy=i*j*(1-c),xz=i*k*(1-b),yz=j*k*(1-a);
      G[0][0]+=re*diag; G[0][1]+=im*diag;
      G[1][0]+=re*xy;   G[1][1]+=im*xy;
      G[2][0]+=re*xz;   G[2][1]+=im*xz;
      G[5][0]+=re*yz;   G[5][1]+=im*yz;
    }
    for (const [a,A] of nodes) for (const [b,B] of nodes) for (const [c,C] of nodes) {
      const W=A*B*C;
      if (!singular) volume(a,b,c,W);
      else {
        // Three pyramids from the singular corner. Jacobian a².
        const X=u=>origin[0]?1-u:u,Y=u=>origin[1]?1-u:u,Z=u=>origin[2]?1-u:u;
        volume(X(a),Y(a*b),Z(a*c),W*a*a);
        volume(X(a*b),Y(a),Z(a*c),W*a*a);
        volume(X(a*b),Y(a*c),Z(a),W*a*a);
      }
    }
  }
  const dynamic=G[0];
  for(let l=0;l<3;l++) {
    let diagonal=q?G[4*l]:dynamic;
    const X=offset[l],Y=offset[(l+1)%3],Z=offset[(l+2)%3];
    for(const e of [-1,0,1]) for(const j of [-1,1]) for(const k of [-1,1]) {
      const h=X+e,oy=+(Y+j===0),oz=+(Z+k===0);
      const singular=h===0&&Y+j*oy===0&&Z+k*oz===0;
      function face(a,b,W) {
        const g=Y+j*a,f=Z+k*b;
        diagonal=add(diagonal,radial(Math.sqrt(h*h+g*g+f*f),
          W*(e?1:-2)*(1-a)*(1-b),q?e*q[l]+j*a*q[(l+1)%3]+k*b*q[(l+2)%3]:0));
      }
      for (const [a,A] of nodes) for (const [b,B] of nodes) {
        if (!singular) face(a,b,A*B);
        else {
          face(oy?1-a:a,oz?1-a*b:a*b,A*B*a);
          face(oy?1-a*b:a*b,oz?1-a:a,A*B*a);
        }
      }
    }
    G[4*l]=diagonal;
  }
  G[3]=G[1]; G[6]=G[2]; G[7]=G[5];
  return G.map((v,l)=>!q&&l%4&&(!offset[Math.floor(l/3)]||!offset[l%3])?zero():scale(v,1/(4*pi)));
}

const octants=array(8,i=>[i>>2,(i>>1)&1,i&1]);

// A mixed interaction tiles only the larger cube. Source contributions
// add, while a receiver test averages over equal child volumes.
function pairs(receiver,source,visit) {
  const delta=receiver.ijk.map((v,l)=>v-source.ijk[l]);
  if(!receiver.child&&!source.child) return visit(delta,1,1);
  const difference=(r,s)=>delta.map((v,l)=>2*v+r[l]-s[l]);
  if(receiver.child&&source.child) return visit(difference(receiver.child,source.child),.5,1);
  for(const bit of octants) visit(difference(receiver.child||bit,source.child||bit),.5,
    receiver.child?1:1/8,bit);
}

// A parent carrier at a child center differs by this unit phasor.
function lift(q,bit) {
  return phasor(dot(q,bit.map(x=>(x-.5)/2)));
}

function parents(leaves,sites,q) {
  let start=0;
  return sites.map(({ijk,center_nm,split})=>{
    if(!split) return leaves[start++];
    const children=leaves.slice(start,start+8);
    start+=8;
    const sum=key=>array(3,i=>children.reduce((s,m)=>add(s,m[key][i]),zero()));
    // Project the field and polarization separately. The material can
    // differ by octant. The true integrated moment requires no rotation.
    const restrict=key=>array(3,i=>children.reduce((s,m)=>
      add(s,mul(conj(lift(q,m.octant)),m[key][i])),zero()));
    const material_field=(q?restrict:sum)('material_field').map(v=>scale(v,1/8));
    return {ijk,center_nm,material_field,moment_nm3:sum('moment_nm3'),
      ...(q?{phase_coefficient_nm3:restrict('phase_coefficient_nm3')}:{}),
      ...(children[0].principal_nm2?{principal_source:children[0].principal_source,
        principal_nm2:children[0].principal_nm2.map((_,k)=>children.reduce((v,m)=>v+m.principal_nm2[k],0))}:{}),
      ...(children[0].oscillator_nm2?{oscillator_nm2:children[0].oscillator_nm2.map(
        (_,k)=>children.reduce((v,m)=>v+m.oscillator_nm2[k],0))}:{}),
      absorption_nm2:children.reduce((s,m)=>s+m.absorption_nm2,0),children};
  });
}

// Use only permutations/reflections preserving the incident carrier.
// Axes with equal absolute carrier components can be exchanged after
// restoring the relative carrier sign. No approximate equivalences.
function orbit(offset,q) {
  const axes=[0,1,2].filter(i=>!q||q[i]===0);
  const order=[0,1,2],sign=[1,1,1];
  const ranked=axes.slice().sort((a,b)=>Math.abs(offset[b])-Math.abs(offset[a]));
  axes.forEach((i,j)=>{order[i]=ranked[j];sign[i]=Math.sign(offset[i])});
  if(q)for(const magnitude of new Set(q.map(Math.abs))){
    if(!magnitude)continue;
    const group=[0,1,2].filter(i=>Math.abs(q[i])===magnitude);
    if(group.length<2)continue;
    const perm=group.slice().sort((a,b)=>offset[b]*Math.sign(q[b])-offset[a]*Math.sign(q[a]));
    group.forEach((i,j)=>{
      const a=perm[j];
      order[i]=a;
      sign[a]=Math.sign(q[a])*Math.sign(q[i]);
    });
  }
  const sorted=order.map(i=>offset[i]*sign[i]);
  return {order,sign,sorted};
}

// Two reflections about transverse midplanes. Ex is even in both,
// Ey odd in both, Ez odd in x and even in y. No fixed-plane sites.
function mirrorMap(sites) {
  const sums=[0,1].map(a=>{
    const u=sites.map(p=>p.ijk[a])
    return Math.min(...u)+Math.max(...u)
  })
  check(sums.every(s=>Number.isSafeInteger(s)&&s%2!==0),'require half-grid mirror planes')
  const rows=[],lookup=new Map()
  sites.forEach(({ijk:[x,y,z]},j)=>{
    if(2*x>sums[0]&&2*y>sums[1]){
      lookup.set([x,y,z].join(),rows.length)
      rows.push(3*j,3*j+1,3*j+2)
    }
  })
  const component=(site,i,j)=>site.tensor?site.tensor[i][j]:i===j?site.contrast:zero()
  const columns=sites.flatMap((site)=>{
    const [x,y,z]=site.ijk
    const a=2*x>sums[0]?1:-1,b=2*y>sums[1]?1:-1
    const col=lookup.get([a>0?x:sums[0]-x,b>0?y:sums[1]-y,z].join())
    check(col!==undefined,'missing mirror representative')
    const ref=sites[rows[col]/3],r=[a,b,1]
    for(let i=0;i<3;i++)for(let j=0;j<3;j++){
      const value=component(site,i,j),target=scale(component(ref,i,j),r[i]*r[j])
      check(abs2(sub(value,target))<=1e-24*(1+abs2(target)),'material violates mirror symmetry')
    }
    return [1,a*b,a].map((sign,i)=>({index:col+i,sign}))
  })
  check(rows.length*4===columns.length,'incomplete mirror quartet')
  return {rows,columns}
}

function assemble(sites,t,count,rhs,q,trial,retain,fold) {
  const cache=new Map();
  const nodes=quadrature(count).map(({mu,weight})=>[(mu+1)/2,weight/2]);
  const matrix=array(rhs.length,()=>array(fold?fold.rows.length:rhs.length,zero));
  function insert(i,j,value) {
    const col=fold?fold.columns[j].index:j;
    const entry=i===j?sub(one,value):scale(value,-1);
    matrix[i][col]=add(matrix[i][col],fold?scale(entry,fold.columns[j].sign):entry);
  }
  sites.forEach((receiver,i)=>sites.forEach((site,j)=>pairs(receiver,site,(offset,size,weight,bit)=>{
    const {order,sign:orientation,sorted}=orbit(offset,q);
    const key=size+':'+sorted.join();
    if(!cache.has(key)) cache.set(key,block(sorted,t*size,nodes,q&&q.map(v=>size*v)));
    // Tile a coarse source by lifting to its child centers. Restrict
    // a coarse receiver with conjugate phase and the 1/8 test weight.
    const G=cache.get(key);
    if(site.tensor) {
      // Return K to laboratory coordinates first. The material tensor
      // acts on the source field, so apply K chi, not chi K.
      const shift=q&&bit?(receiver.child?lift(q,bit):conj(lift(q,bit))):one;
      order.forEach((a,u)=>{
        const row=order.map((b,v)=>scale(G[3*u+v],a===b?1:orientation[a]*orientation[b]));
        for(let b=0;b<3;b++) {
          const value=row.reduce((sum,z,v)=>add(sum,mul(z,site.tensor[order[v]][b])),zero());
          insert(3*i+a,3*j+b,scale(mul(value,shift),weight));
        }
      });
      return;
    }
    let contrast=site.contrast;
    if(q&&bit) {
      const shift=lift(q,bit);
      contrast=mul(contrast,receiver.child?shift:conj(shift));
    }
    order.forEach((a,u)=>order.forEach((b,v)=>{
      const sign=a===b?1:orientation[a]*orientation[b];
      insert(3*i+a,3*j+b,scale(mul(G[3*u+v],contrast),sign*weight));
    }));
  })));
  if(retain) retain(matrix);
  if(trial) return matrix.map((row,i)=>row.reduce((s,v,j)=>sub(s,mul(v,trial[j])),rhs[i]));
  const {field:reduced,min_pivot}=fold?
    solve(fold.rows.map(i=>matrix[i].slice()),fold.rows.map(i=>rhs[i])):
    solve(matrix.map(row=>row.slice()),rhs.slice());
  const field=fold?fold.columns.map(({index,sign})=>scale(reduced[index],sign)):reduced;
  const error=matrix.map((row,i)=>row.reduce((s,v,j)=>sub(s,mul(v,reduced[j])),rhs[i]));
  const residual=Math.sqrt(norm2(error)/norm2(rhs));
  return {field,min_pivot,residual,blocks:cache.size};
}

// Test the same coarse field against eight half-pitch pulses per cube.
// With a carrier, parent -> child coefficients need the center phase.
// This evaluates a projected continuum residual without a second solve.
function spatial(sites,t,nodes,rhs,q,field,direction,spatial_rtol,rtol,goalScale,weights,retainMode) {
  if(sites.length>8) return {status:'over_budget',limit:'64 child cells'};
  const children=[],test=[],lifted=[],rotations=[];
  const half=q&&q.map(x=>x/2);
  sites.forEach(({ijk,contrast,tensor},i)=>{
    for(const x of [-1,1]) for(const y of [-1,1]) for(const z of [-1,1]) {
      const signs=[x,y,z],phase=phasor(t*dot(direction,signs)/4);
      const shift=q?phase:one;
      const drive=q?phase:scale(phase,form(t/2,direction)/form(t,direction));
      rotations.push(conj(shift));
      children.push({ijk:ijk.map((v,j)=>2*(v-sites[0].ijk[j])+(1+signs[j])/2),contrast,tensor});
      for(let l=0;l<3;l++) {
        lifted.push(mul(field[3*i+l],shift));
        test.push(mul(rhs[3*i+l],drive));
      }
    }
  });
  const offsets=new Set();
  for(const a of children) for(const b of children) {
    const diff=a.ijk.map((x,i)=>x-b.ijk[i]);
    offsets.add(orbit(diff,q).sorted.join());
  }
  if(offsets.size>128) return {status:'over_budget',limit:'128 child blocks',blocks:offsets.size};
  const evaluate=n=>children.every(({contrast,tensor})=>!tensor&&abs2(contrast)===0)
    ?test.map((v,i)=>sub(v,lifted[i])):assemble(children,t/2,n,test,half,lifted);
  let A;
  const coarse=evaluate(nodes),fine=(goalScale||retainMode)?
    assemble(children,t/2,2*nodes,test,half,lifted,m=>{A=m}):evaluate(2*nodes);
  const count=children.length;
  const projected_rms=Math.sqrt(norm2(fine)/count);
  const quadrature_change=Math.sqrt(norm2(fine.map((v,i)=>sub(v,coarse[i])))/count);
  let parent2=0;
  const cells=sites.map(({ijk},i)=>{
    const average=array(3,zero);
    const residual=fine.slice(24*i,24*(i+1));
    residual.forEach((v,j)=>{
      const corrected=mul(v,rotations[8*i+Math.floor(j/3)]);
      average[j%3]=add(average[j%3],scale(corrected,1/8));
    });
    parent2+=norm2(average);
    return {ijk,residual_rms:Math.sqrt(norm2(residual)/8)};
  });
  const parent_rms=Math.sqrt(parent2/sites.length);
  // Reciprocal tensors are complex symmetric. Their induced 1- and
  // infinity-norms coincide, bounding the spectral norm.
  const max_chi=Math.max(...sites.map(s=>s.tensor?
    Math.max(...s.tensor.map(row=>row.reduce((a,z)=>a+Math.hypot(...z),0))):
    Math.sqrt(abs2(s.contrast))));
  const kR=t*Math.cbrt(3*sites.length/(4*pi));
  // A = I - K chi. Static longitudinal projection has norm <= 1.
  // The regular remainder has norm <= 3(kR)^2/4 by the Schur test.
  const operator_bound=1+max_chi*(1+.75*kR*kR);
  const coarse_field_rms=Math.sqrt(norm2(field)/sites.length);
  const estimated_relative_floor=projected_rms/(operator_bound*coarse_field_rms);
  check(Number.isFinite(estimated_relative_floor),'nonfinite projected residual');
  const status=Math.max(parent_rms,quadrature_change)>rtol?'quadrature_unresolved':
    estimated_relative_floor>spatial_rtol?'exceeds_tolerance':'inconclusive';
  if(retainMode) retainMode((kernel)=>modeWork(A,fine,lifted,children,sites,kernel));
  const goal=goalScale?absorptionGoal(A,fine,lifted,children,cells,goalScale,rtol,weights):null;
  return {status,...(goal?{goal}:{}),blocks:offsets.size,projected_rms,parent_rms,quadrature_change,
    operator_bound,coarse_field_rms,estimated_relative_floor,spatial_rtol,cells};
}

function residual(M,x,b) {
  const error=M.map((row,i)=>row.reduce((s,v,j)=>sub(s,mul(v,x[j])),b[i]));
  return Math.sqrt(norm2(error)/Math.max(Number.MIN_VALUE,norm2(b)));
}

// A receiver supplies a complex row on child polarizations. Apply the
// transpose, since this row already includes conjugation of its analyzer.
function modeWork(A,r,u,children,sites,kernel) {
  const row=kernel(children.map(({contrast,tensor},i)=>({
    contrast,tensor,center:sites[Math.floor(i/8)].center_nm,bits:octants[i%8]
  })));
  const transpose=A.map((_,i)=>A.map(a=>a[i]));
  const dual=solve(transpose.map(a=>a.slice()),row.slice()).field;
  const dual_residual=residual(transpose,dual,row);
  const lifted=row.reduce((s,v,i)=>add(s,mul(v,u[i])),zero());
  let change=zero();
  const cells=sites.map(({ijk},i)=>{
    let work=zero();
    for(let j=24*i;j<24*(i+1);j++) work=add(work,mul(dual[j],r[j]));
    change=add(change,work);
    return {ijk,work_sqrt_W:work};
  });
  check([dual_residual,...lifted,...change].every(Number.isFinite),'nonfinite receiver goal');
  return {dual_residual,lifted,change,cells};
}

// Exact secant of the quadratic observable on the two discrete spaces.
// Split the dual work by residual support, not by local dissipation.
function absorptionGoal(A,r,u,children,cells,scale_nm2,rtol,weights) {
  const correction=solve(A.map(row=>row.slice()),r.slice()).field;
  const adjoint=A.map((_,i)=>A.map(row=>conj(row[i])));
  let delta_nm2=0;
  const gradient=u.map((v,i)=>{
    const j=Math.floor(i/3);
    const factor=weights?weights[Math.floor(j/8)][j%8]:1;
    const tensor=children[j].tensor;
    if(tensor) {
      // For real symmetric loss B, the exact finite difference is
      // Re[(w-u)^H B(w+u)]. Keep all Cartesian cross terms.
      const g=tensor[i%3].reduce((s,z,k)=>{
        const idx=3*j+k;
        return add(s,scale(add(scale(u[idx],2),correction[idx]),z[1]));
      },zero());
      const grad=scale(g,scale_nm2*factor);
      delta_nm2+=mul(conj(correction[i]),grad)[0];
      return grad;
    }
    const weight=scale_nm2*children[j].contrast[1]*factor;
    const w=add(v,correction[i]);
    delta_nm2+=weight*(abs2(w)-abs2(v));
    return scale(add(w,v),weight);
  });
  const dual=solve(adjoint.map(row=>row.slice()),gradient.slice()).field;
  const primal_residual=residual(A,correction,r);
  const dual_residual=residual(adjoint,dual,gradient);
  let sum=0;
  cells.forEach((cell,i)=>{
    let work=0;
    for(let j=24*i;j<24*(i+1);j++) work+=mul(conj(dual[j]),r[j])[0];
    cell.absorption_work_nm2=work;
    sum+=work;
  });
  const closure_nm2=sum-delta_nm2;
  check([primal_residual,dual_residual,delta_nm2,closure_nm2].every(Number.isFinite),
    'nonfinite absorption goal');
  return {weighted:!!weights,delta_nm2,closure_nm2,primal_residual,dual_residual,
    linear_solve_resolved:Math.max(primal_residual,dual_residual)<=rtol};
}


// Angular generator acting on a vector times its finite-cube form.
// All sinc arguments are bounded by 2, away from their first zeros.
function rotationTerms(u,delta,kd,r,k) {
  const grad=delta.map(v=>{
    const x=kd*v/2
    return kd/2*(Math.abs(x)<.001?-x*(1/3+x*x*(1/45+2*x*x/945)):1/Math.tan(x)-1/x)
  })
  return array(3,a=>{
    const i=(a+1)%3,j=(a+2)%3
    return [k*(r[i]*u[j]-r[j]*u[i]),u[i]*grad[j]-u[j]*grad[i]]
  })
}
function spin(v,a,l) {
  if(l===a)return zero()
  const [x,y]=v[3-a-l]
  return l===(a+1)%3?[y,-x]:[-y,x]
}

module.exports=function cubewave({
  torque_origin_nm:O,axial_torque=false,mirror_xy=false,wavelength_nm,pitch_nm:d,cells,sphere,force_irradiance_W_m2:I,counter,origin_nm=[0,0,0],background_n:host=1,
  refine_ijk=[],absorption_goal=false,goal_weights,spatial_check=false,spatial_rtol=.05,basis='constant',direction=[0,0,1],polarization=[1,0,0],nodes=5,polar_nodes=8,rtol=1e-5
},onMode) {
  const retainMode=typeof onMode==='function'?onMode:null;
  check([wavelength_nm,d,host,rtol].every(v=>Number.isFinite(v)&&v>0)&&rtol<1&&vector(origin_nm),
    "require positive lengths, host index and tolerance with valid origin");
  if(I!==undefined)check(host===1&&Number.isFinite(I)&&I>0,
    "radiation force requires vacuum and positive irradiance");
  check(sphere===undefined,"only explicit full cubes supported");
  check(typeof mirror_xy==='boolean'&&Array.isArray(cells)&&cells.length&&cells.length<=(mirror_xy?256:64),
    "require 1 to 64 independent cubes");
  check(Number.isInteger(nodes)&&nodes>=2&&nodes<=8&&Number.isInteger(polar_nodes)&&
    polar_nodes>=3&&polar_nodes<=24,"require 2–8 volume and 3–24 polar nodes");
  const E=incident(direction,polarization),k=2*pi*host/wavelength_nm,t=k*d;
  check(typeof axial_torque==='boolean'&&(!axial_torque||(I!==undefined&&counter===undefined&&
    direction[0]===0&&direction[1]===0&&polar_nodes>=6)),
    'axial_torque requires single axial beam, force irradiance and at least six polar nodes')
  const torque=O!==undefined;
  if(torque)check(I!==undefined&&vector(O)&&O.every(x=>Math.abs(k*x)<1e8),
    'require finite torque origin and vacuum force irradiance');
  const extJ=[0,0,0];
  let backward
  const reverseRhs=[]
  if(counter!==undefined){
    check(I!==undefined&&counter&&basis==='constant'&&!spatial_check&&!retainMode&&
      Array.isArray(counter.amplitude)&&counter.amplitude.length===2&&
      counter.amplitude.every(Number.isFinite),
      "counter requires vacuum force, constant basis, no spatial check and complex amplitude")
    backward=incident(direction.map(v=>-v),counter.polarization??polarization)
      .map(v=>mul(v,counter.amplitude))
  }
  check(t>=1e-4&&t<=2,"require .0001 ≤ host kd ≤ 2");
  check(basis==='constant'||basis==='incident',"invalid cube basis");
  check(typeof spatial_check==='boolean'&&Number.isFinite(spatial_rtol)&&spatial_rtol>0&&spatial_rtol<1,
    'expected boolean spatial_check and relative spatial tolerance in (0,1)');
  check(typeof absorption_goal==='boolean'&&(!absorption_goal||spatial_check),'absorption_goal requires spatial_check');
  if(goal_weights!==undefined)
    check(absorption_goal&&Array.isArray(goal_weights)&&goal_weights.length===cells.length&&
      goal_weights.every(row=>Array.isArray(row)&&row.length===8&&row.every(Number.isFinite)),
      'goal_weights requires absorption_goal and eight finite weights per cell');
  const q=basis==='incident'?direction.map(v=>t*v):null;
  check(Array.isArray(refine_ijk)&&refine_ijk.length<=cells.length&&
    refine_ijk.every(x=>vector(x)&&x.every(Number.isSafeInteger)),'expected integer triples in refine_ijk');
  const targets=new Set(refine_ijk.map(x=>x.join()));
  check(targets.size===refine_ijk.length,'duplicate refinement target');
  check(!targets.size||!spatial_check,'local refinement requires spatial_check off');
  if(mirror_xy)check(!targets.size&&!spatial_check&&!retainMode&&!q&&
    direction[0]===0&&direction[1]===0&&[E,backward].filter(Boolean).every(e=>abs2(e[1])+abs2(e[2])===0),
    'mirror_xy requires axial x-polarized constant basis without refinement')
  const used=new Set(),rhs=[],leaves=[];
  let max_internal_kd=0;
  const sites=cells.map(({ijk,n,n_octants,oriented_lorentz:L,principal,fill=1,fill_fraction=1,point})=>{
    check(fill===1&&fill_fraction===1&&point===undefined,"only unshifted full cubes supported");
    check(vector(ijk)&&ijk.every(Number.isSafeInteger)&&!used.has(ijk.join()),"distinct integer ijk required");
    used.add(ijk.join());
    const center_nm=ijk.map((u,a)=>origin_nm[a]+u*d);
    check(center_nm.every(v=>Math.abs(k*v)<1e8),"origin too distant for phase accuracy");
    const split=targets.delete(ijk.join());
    if(n_octants!==undefined)
      check(split&&n===undefined&&Array.isArray(n_octants)&&n_octants.length===8,
        "Use either n or eight indices on a refined cube");
    let tensor,modes,bound;
    if(L!==undefined||principal!==undefined) {
      check(n===undefined&&n_octants===undefined&&(L===undefined||principal===undefined),
        "oriented_lorentz or principal requires exclusive material");
      if(principal!==undefined){
        const {axes,indices,source,wavelength_nm:valid}=principal??{};
        check(typeof source==='string'&&source.trim()&&valid===wavelength_nm&&
          Array.isArray(axes)&&axes.length===3&&axes.every(vector)&&
          axes.every((a,i)=>axes.every((b,j)=>Math.abs(dot(a,b)-Number(i===j))<=1e-12))&&
          Array.isArray(indices)&&indices.length===3,
          "principal requires source, matching wavelength, orthonormal axes and three indices");
        modes=axes.map((a,j)=>({a,chi:epsilon(indices[j])}));
      }else modes=require('./materials.cjs').resonances(L,wavelength_nm);
      const background=principal===undefined?L.epsilon_inf:0;
      tensor=array(3,i=>array(3,j=>modes.reduce((z,{a,chi})=>
        add(z,scale(chi,a[i]*a[j]/host**2)),[i===j?background/host**2-1:0,0])));
      bound=Math.max(...tensor.map((row,i)=>row.reduce((sum,z,j)=>
        sum+Math.hypot(...(i===j?add(z,one):z)),0)));
    }
    let index=0;
    for(const child of split?octants:[null]) {
      const eps=tensor?[bound,0]:scale(epsilon(n_octants?n_octants[index++]:n),1/host**2);
      const contrast=tensor?null:sub(eps,one);
      max_internal_kd=Math.max(max_internal_kd,t*(split ? .5 : 1)*Math.sqrt(Math.hypot(...eps)));
      const local=child?center_nm.map((v,a)=>v+(child[a]-.5)*d/2):center_nm;
      const size=child ? .5 : 1;
      const drive=scale(phasor(k*dot(local,direction)),q?1:form(t*size,direction));
      E.forEach((v,l)=>{
        const f=mul(v,drive)
        if(!backward){rhs.push(f);return}
        const b=mul(backward[l],conj(drive))
        reverseRhs.push(b)
        rhs.push(add(f,b))
      });
      leaves.push({ijk,center_nm:local,contrast,child,size,tensor,modes,principal});
    }
    return {ijk,center_nm,split};
  });
  check(!targets.size,'refine_ijk must identify occupied cubes');
  const fold=mirror_xy?mirrorMap(leaves):null;
  if(!fold&&leaves.length>64) return {status:"over_budget",leaf_cells:leaves.length};
  const offsets=new Set();
  for(const a of sites) for(const b of sites) {
    check(a.ijk.every((v,j)=>Math.abs(v-b.ijk[j])<=256),"unsupported cube span");
  }
  for(const a of leaves) for(const b of leaves) pairs(a,b,(delta,size)=>{
    offsets.add(size+':'+orbit(delta,q).sorted.join());
  });
  if(offsets.size>128) return {status:"over_budget",blocks:offsets.size};
  if(backward)check(norm2(rhs)>1e-20*leaves.length,
    "unresolved incident cancellation at cell averages, refine cells")
  const run=count=>assemble(leaves,t,count,rhs,q,null,null,fold);
  const fine=run(2*nodes),coarse=run(nodes);
  if(fold)check(Math.max(fine.residual,coarse.residual)<1e-9,'mirror expansion fails full equations');
  const weightedNorm=v=>v.reduce((s,z,i)=>s+abs2(z)*leaves[Math.floor(i/3)].size**3,0);
  const field_change=Math.sqrt(weightedNorm(fine.field.map((z,i)=>sub(z,coarse.field[i])))/
    Math.max(weightedNorm(fine.field),Number.MIN_VALUE));
  let spinExt=0;
  let absorption_nm2=0,extinction_nm2=0,counterExt=0;
  const resolved=leaves.map(({ijk,center_nm,contrast,child,size,tensor,modes,principal},i)=>{
    const volume=(size*d)**3;
    const material_field=fine.field.slice(3*i,3*i+3);
    const induced=tensor?tensor.map(row=>row.reduce((z,x,j)=>
      add(z,mul(x,material_field[j])),zero())):material_field.map(v=>mul(v,contrast));
    const coefficient=induced.map(v=>scale(v,volume/(4*pi)));
    const pieces=modes?.map(({a,chi})=>k*volume*chi[1]/host**2*abs2(projection(a,material_field)));
    const loss=pieces?pieces.reduce((a,b)=>a+b,0):k*volume*contrast[1]*norm2(material_field);
    absorption_nm2+=loss;
    coefficient.forEach((p,l)=>{extinction_nm2+=4*pi*k*mul(conj(rhs[3*i+l]),p)[1]});
    if(backward)coefficient.forEach((p,l)=>{counterExt+=4*pi*k*mul(conj(reverseRhs[3*i+l]),p)[1]});
    if(axial_torque)spinExt+=4*pi*k*(mul(conj(rhs[3*i+1]),coefficient[0])[0]-
      mul(conj(rhs[3*i]),coefficient[1])[0]);
    if(torque){
      const r=center_nm.map((x,a)=>x-O[a])
      function work(dir,v){
        const terms=rotationTerms(dir,q?[0,0,0]:dir,t*size,r,k)
        terms.forEach((z,a)=>coefficient.forEach((p,l)=>{
          const J=add(mul(z,v[l]),spin(v,a,l))
          extJ[a]+=4*pi*k*mul(conj(J),p)[1]
        }))
      }
      const drive=rhs.slice(3*i,3*i+3)
      if(backward){
        const rev=reverseRhs.slice(3*i,3*i+3)
        work(direction,drive.map((v,l)=>sub(v,rev[l])))
        work(direction.map(x=>-x),rev)
      }else work(direction,drive)
    }
    const moment_nm3=q?coefficient.map(v=>scale(v,form(t*size,direction))):coefficient;
    return {...(child?{octant:child}:{ijk}),center_nm,material_field,moment_nm3,absorption_nm2:loss,
      ...(principal?{principal_nm2:pieces,principal_source:principal.source}:pieces?{oscillator_nm2:pieces}:{}),...(q?{phase_coefficient_nm3:coefficient}:{})};
  });
  function far(N) {
    let total=0,parallel=0;
    const channels=axial_torque?array(2*N,()=>0):null;
    const ring=[],scatJ=[0,0,0];
    const recoil=[0,0,0];
    for (const {mu,weight} of quadrature(N)) for(let j=0;j<2*N;j++) {
      const a=pi*(j+.5)/N,s=Math.sqrt(1-mu*mu);
      const u=[s*Math.cos(a),s*Math.sin(a),mu];
      const F=array(3,zero);
      const orbitJ=torque?array(3,()=>array(3,zero)):null;
      const delta=q?u.map((v,i)=>v-direction[i]):u;
      const full=form(t,delta),half=refine_ijk.length?form(t/2,delta):0;
      resolved.forEach(({center_nm:r,moment_nm3,phase_coefficient_nm3,octant})=>{
        const p=phase_coefficient_nm3??moment_nm3;
        const f=scale(phasor(-k*dot(r,u)),octant?half:full);
        p.forEach((z,l)=>{F[l]=add(F[l],mul(z,f))});
        if(torque){
          const terms=rotationTerms(u,delta,octant?t/2:t,r.map((x,a)=>x-O[a]),k)
          terms.forEach(([arm,diff],a)=>{
            const g=mul(f,[arm,-diff])
            p.forEach((z,l)=>{orbitJ[a][l]=add(orbitJ[a][l],mul(g,z))})
          })
        }
      });
      const axial=projection(u,F);
      const ds=weight*pi/N*k**4*norm2(F.map((z,l)=>sub(z,scale(axial,u[l]))));
      if(torque){
        const transverse=F.map((z,l)=>conj(sub(z,scale(axial,u[l]))))
        orbitJ.forEach((row,a)=>row.forEach((v,l)=>{
          scatJ[a]+=weight*pi/N*k**4*mul(transverse[l],add(v,spin(F,a,l)))[0]
        }))
      }
      total+=ds;
      if(channels){
        // Tangent components co-rotate with azimuth. Their Fourier order
        // labels total Jz, so there is no extra spin term in the recoil.
        ring.push([projection([mu*Math.cos(a),mu*Math.sin(a),-s],F),
          projection([-Math.sin(a),Math.cos(a),0],F)]);
        if(j===2*N-1){
          for(let m=-N;m<N;m++){
            let x=zero(),y=zero()
            ring.forEach(([p,b],l)=>{
              const phase=phasor(-m*pi*l/N)
              x=add(x,mul(phase,p))
              y=add(y,mul(phase,b))
            })
            channels[m+N]+=weight*2*pi*k**4*(abs2(x)+abs2(y))/(2*N)**2
          }
          ring.length=0
        }
      }
      if(I!==undefined){
        for(let l=0;l<3;l++)recoil[l]+=u[l]*ds;
        parallel+=.5*ds*u.reduce((s,v,l)=>s+(v-direction[l])**2,0);
      }
    }
    const angular=channels?.reduce((v,p,i)=>v+(i-N)*p,0)
    return {total,parallel,recoil,angular,channels,scatJ};
  }
  const high=far(2*polar_nodes),low=far(polar_nodes),scattering_nm2=high.total;
  const angular_change=Math.abs(scattering_nm2-low.total)/Math.max(Number.MIN_VALUE,scattering_nm2);
  const balance_error_nm2=extinction_nm2-scattering_nm2-absorption_nm2;
  const balance=Math.abs(balance_error_nm2)/Math.max(Number.MIN_VALUE,scattering_nm2+absorption_nm2);
  let momentum,momentum_change=0;
  if(I!==undefined){
    const factor=I*1e-18/299792458;
    const cross=direction.map((v,j)=>v*(extinction_nm2-2*counterExt)-high.recoil[j]);
    const longitudinal=absorption_nm2+high.parallel-2*counterExt;
    const change=Math.hypot(...high.recoil.map((v,j)=>v-low.recoil[j]));
    momentum_change=change/Math.max(Number.MIN_VALUE,scattering_nm2);
    momentum={scattered_first_nm2:high.recoil,force_N:cross.map(v=>v*factor),
      longitudinal_N:longitudinal*factor,closure_N:(dot(cross,direction)-longitudinal)*factor,
      quadrature_change_N:change*factor,irradiance_W_m2:I};
    if(torque){
      const unit=factor/k*1e-9
      const change=Math.hypot(...high.scatJ.map((v,a)=>v-low.scatJ[a]))
      const torque_N_m=extJ.map((v,a)=>unit*(v-high.scatJ[a]))
      check(torque_N_m.every(Number.isFinite),'unresolved vector torque')
      momentum_change=Math.max(momentum_change,change/Math.max(Number.MIN_VALUE,scattering_nm2))
      momentum.torque={origin_nm:O,extinction_nm2:extJ,scattered_nm2:high.scatJ,
        torque_N_m,quadrature_change_N_m:unit*change}
    }
    if(axial_torque){
      const unit=factor/k*1e-9;
      const tail=g=>g.channels.reduce((v,p,i)=>v+(Math.abs(i-g.channels.length/2)>=g.channels.length/2-1?
        p*g.channels.length/2:0),0);
      const error=Math.abs(high.angular-low.angular)+tail(high)+tail(low)
      momentum_change=Math.max(momentum_change,error/Math.max(Number.MIN_VALUE,scattering_nm2))
      momentum.axial_torque={origin_nm:[0,0,0],extinction_nm2:spinExt,scattered_nm2:high.angular,
        first_m:-2*polar_nodes,scattering_by_m_nm2:high.channels,
        torque_N_m:unit*(spinExt-high.angular),angular_indicator_N_m:unit*error}
      check(Number.isFinite(momentum.axial_torque.torque_N_m),'unresolved axial torque')
    }
    if(backward){
      momentum.extinction_by_wave_nm2=[extinction_nm2-counterExt,counterExt]
      momentum.counter_irradiance_W_m2=I*abs2(counter.amplitude)
      check(Number.isFinite(momentum.counter_irradiance_W_m2),"invalid counter irradiance")
    }
    check([...momentum.force_N,momentum.longitudinal_N,momentum.closure_N,momentum.quadrature_change_N].every(Number.isFinite),
      "unresolved force");
  }
  const metric=Math.max(field_change,angular_change,balance,fine.residual,momentum_change);
  check([metric,max_internal_kd,extinction_nm2].every(Number.isFinite),"unresolved cube system");
  const moments=refine_ijk.length?parents(resolved,sites,q):resolved;
  const screen=spatial_check?spatial(leaves,t,nodes,rhs,q,fine.field,direction,spatial_rtol,rtol,absorption_goal?k*(d/2)**3:0,goal_weights,retainMode):null;
  const ok=metric<=rtol&&(!screen||(screen.status==='inconclusive'&&screen.goal?.linear_solve_resolved!==false));
  return {status:ok?"computed":"unresolved",...(momentum?{momentum}:{}),moments,extinction_nm2,scattering_nm2,
    absorption_nm2,balance_error_nm2,diagnostics:{...(fold?{independent_cells:fold.rows.length/3}:{}),leaf_cells:leaves.length,...(screen?{spatial:screen}:{}),basis,host_kd:t,max_internal_kd,
      nodes:2*nodes,polar_nodes:2*polar_nodes,blocks:fine.blocks,min_pivot:fine.min_pivot,
      residual:fine.residual,field_change,angular_change,balance,metric,rtol,grid_refinement_verified:false}};
};
