'use strict'
// Independent electrostatic cell problem. Periodic continuous Q1 trials
// give an energy upper bound. Rotate the dual solution for a lower bound.
const pi=Math.PI
function check(ok,msg) { if (!ok) throw new RangeError(msg) }
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0)
const det=A=>A[0][0]*A[1][1]-A[0][1]**2
const map=(A,f)=>A.map((row,i)=>row.map((v,j)=>f(v,i,j)))
const trace=A=>A[0][0]+A[1][1]
const gap=A=>Math.hypot(A[0][0]-A[1][1],2*A[0][1])

// The mixed bilinear term has zero mean and variance 1/12 on [0,1].
function cell(rows,px,py,k,graded) {
  const nx=rows[0].length*k,ny=rows.length*k,N=nx*ny
  const edges=t=>graded?(1-Math.cos(pi*t))/2:t
  const elements=[]
  const diagonal=new Float64Array(N)
  const zero=()=>new Float64Array(N)
  const rhs=[zero(),zero()]
  for (let j=0;j<ny;j++) for (let i=0;i<nx;i++) {
    const pitch=(index,P,count)=>P*k/count*(edges((index%k+1)/k)-edges((index%k)/k))
    const dx=pitch(i,px,nx),dy=pitch(j,py,ny)
    const weight=rows[Math.floor(j/k)][Math.floor(i/k)]*dx*dy/(px*py)
    const id=(a,b)=>a%nx+nx*(b%ny)
    const ids=[id(i,j),id(i+1,j),id(i,j+1),id(i+1,j+1)]
    const u=.5/dx,v=.5/dy,w=(u*u+v*v)/3
    for (let l=0;l<4;l++) {
      diagonal[ids[l]]+=weight*(u*u+v*v+w)
      rhs[0][ids[l]]+=weight*u*(l%2?1:-1)
      rhs[1][ids[l]]+=weight*v*(l>=2?1:-1)
    }
    elements.push({ids,u,v,w,weight})
  }
  function stiffness(x) {
    const y=zero()
    for (const {ids:[a,b,c,d],u,v,w,weight} of elements) {
      const X=u*u*(x[b]+x[d]-x[a]-x[c])
      const Y=v*v*(x[c]+x[d]-x[a]-x[b])
      const Z=w*(x[a]+x[d]-x[b]-x[c])
      y[a]+=weight*(-X-Y+Z)
      y[b]+=weight*( X-Y-Z)
      y[c]+=weight*(-X+Y-Z)
      y[d]+=weight*( X+Y+Z)
    }
    y[0]=0 // Fix the arbitrary potential at one periodic node.
    return y
  }
  function minimize(r) {
    r[0]=0
    const x=zero(),p=r.map((v,i)=>v/diagonal[i])
    let rz=dot(r,p),steps=0
    const scale=Math.max(1,Math.sqrt(dot(r,r)))
    while (Math.sqrt(dot(r,r))>1e-11*scale && steps<400) {
      const y=stiffness(p),den=dot(p,y)
      check(den>0,'Unresolved static stiffness')
      const alpha=rz/den
      let next=0
      for (let i=1;i<N;i++) {
        x[i]+=alpha*p[i]
        r[i]-=alpha*y[i]
        next+=r[i]*r[i]/diagonal[i]
      }
      for (let i=1;i<N;i++) p[i]=r[i]/diagonal[i]+next/rz*p[i]
      rz=next
      steps++
    }
    return {x,steps,residual:Math.sqrt(dot(r,r))/scale}
  }
  const solutions=rhs.map(minimize)
  const energy=[[0,0],[0,0]]
  for (const {ids:[a,b,c,d],u,v,w,weight} of elements) {
    const field=solutions.map(({x},i)=>[
      (i===0?1:0)-u*(x[b]+x[d]-x[a]-x[c]),
      (i===1?1:0)-v*(x[c]+x[d]-x[a]-x[b]),
      Math.sqrt(w)*(x[a]+x[d]-x[b]-x[c])])
    for (let i=0;i<2;i++) for (let j=0;j<2;j++) energy[i][j]+=weight*dot(field[i],field[j])
  }
  return {energy,solves:solutions.map(({steps,residual})=>({steps,residual}))}
}

module.exports=function crossedstatic(spec,base,result) {
  const {period_nm:px,period_y_nm:py=px,wavelength_nm:w,thickness_nm:d,indices}=base
  const k=spec?.subdivisions
  check(!base.layers && (base.incident_n??1)===1 && (base.substrate_n??1)===1 &&
    (base.angle_deg??0)===0 && (base.azimuth_deg??0)===0 &&
    Number.isInteger(k) && k>=2 && k<=32 && indices.length*indices[0].length*k*k<=4096,
    'Use a single normal air slab and 2..32 subdivisions up to 4096 static nodes')
  const eps=map(indices,z=>{
    const n=Array.isArray(z)?z[0]:z
    check((!Array.isArray(z)||z[1]===0) && n>0 && Number.isFinite(n*n),'Use real dielectric indices')
    return n*n
  })
  function model(graded) {
    const primal=cell(eps,px,py,k,graded),dual=cell(map(eps,v=>1/v),px,py,k,graded)
    const A=primal.energy,D=dual.energy
    // For a symmetric 2x2 D, R D^-1 R^T = D/det(D).
    const B=map(D,v=>v/det(D))
    const diff=map(A,(v,i,j)=>v-B[i][j])
    const scale=Math.sqrt(det(A)/det(B))
    const denominator=Math.sqrt((A[0][0]*B[1][1]+A[1][1]*B[0][0]-2*A[0][1]*B[0][1])/det(B)+2*scale)
    const estimate=map(A,(v,i,j)=>(v+scale*B[i][j])/denominator)
    const midpoint=map(A,(v,i,j)=>(v+B[i][j])/2)
    // If -D <= error <= D as quadratic forms, then
    // |error_ij| <= sqrt(D_ii D_jj). This includes mixed entries.
    const radius=map(A,(_,i,j)=>Math.sqrt(Math.max(0,diff[i][i])*Math.max(0,diff[j][j]))/2)
    const width=(trace(diff)+gap(diff))/2
    check(Number.isFinite(width) && det(A)>0 && det(B)>0 &&
      (trace(diff)-gap(diff))/2>=-1e-9*trace(A),'Invalid static energy intervals')
    // The geometric mean is an estimate. Power is not monotone in index.
    const split=gap(estimate),center=trace(estimate)/2
    const values=[center+split/2,center-split/2]
    const reflection=values.map(e=>{
      const n=Math.sqrt(e),r=(1-n)/(1+n),phase=4*pi*n*d/w
      const c=Math.cos(phase),s=Math.sin(phase)
      const den=(1-r*r*c)**2+(r*r*s)**2
      return [r*(1-c)*(1+r*r)/den,-r*s*(1-r*r)/den]
    })
    const R=reflection.map(([x,y])=>x*x+y*y)
    const cross_R=split?reflection[0].reduce((s,v,i)=>
      s+((v-reflection[1][i])*estimate[0][1]/split)**2,0):0
    const J=result.orders.find(o=>o.side==='R' && !o.m && !o.n).jones
    const crossed_cross_R=J[1][0][0]**2+J[1][0][1]**2
    const dx=split?(estimate[0][0]-estimate[1][1])/split:0
    const slab_R=[dx,-dx].map(x=>((1+x)*R[0]+(1-x)*R[1])/2)
    const solves=[...primal.solves,...dual.solves]
    check([cross_R,...slab_R,...solves.map(s=>s.residual)].every(Number.isFinite),'Unresolved static slab')
    return {upper:A,lower:B,midpoint,radius,width:Math.max(0,width),estimate,slab_R,cross_R,crossed_cross_R,
      crossed_minus_slab_R:slab_R.map((r,i)=>result.R[i]-r),solves}
  }
  return {subdivisions:k,shape:[k*indices[0].length,k*indices.length],
    max_index_period_over_wavelength:Math.sqrt(Math.max(...eps.flat()))*Math.max(px,py)/w,
    uniform:model(false),graded:model(true),warnings:['static_bounds_only','finite_period_unbounded']}
}
