'use strict'

// Fourier-Galerkin x, analytic z propagation for a 1D lamellar stack.
// Complex matrices have [real,imag] entries and retain both incident columns.
const reduce=require('./block.cjs')
const pi=Math.PI, Z=[0,0], O=[1,0]
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i))
const mat=(n,m,f)=>array(n,i=>array(m,j=>f(i,j)))
const eye=n=>mat(n,n,(i,j)=>i===j?O:Z)
const add=([a,b],[c,d])=>[a+c,b+d]
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const scale=([a,b],v)=>[a*v,b*v]
const abs2=([a,b])=>a*a+b*b
const reciprocal=([a,b])=>scale([a,-b],1/(a*a+b*b))
const map=(A,f)=>A.map((r,i)=>r.map((z,j)=>f(z,i,j)))
const sum=(A,B,s=1)=>map(A,(z,i,j)=>add(z,scale(B[i][j],s)))
const norm=A=>Math.max(...A.map(r=>r.reduce((s,v)=>s+Math.hypot(...v),0)))
function product(A,B) {
  return mat(A.length,B[0].length,(i,j)=>{
    let x=0,y=0
    for (let k=0;k<B.length;k++) {
      const a=A[i][k], b=B[k][j]
      x+=a[0]*b[0]-a[1]*b[1]
      y+=a[0]*b[1]+a[1]*b[0]
    }
    return [x,y]
  })
}
function check(ok,message) {
  if (!ok) throw new RangeError(message)
}
function inverse(A) {
  const I=eye(A.length)
  const X=reduce(A.map((row,i)=>row.concat(I[i],[Z]))).map(row=>row.slice(0,A.length))
  check(norm(A)*norm(X)<1e10,'Ill-conditioned modal solve')
  return X
}
function epsilon(n) {
  if (Number.isFinite(n)) n=[n,0]
  check(Array.isArray(n) && n.length===2 && n.every(Number.isFinite) &&
    n[0]>0 && n[1]>=0,'Use passive index n or [n,k]')
  return mul(n,n)
}

// For state [E=(Ex,Ey), g=Z0(Hy,-Hx)], d/d(k0 z) = i [0 A; B 0].
// Normal displacement is continuous through vertical lamellar walls.
function generator({fill,shift_nm=0,ridge_n,groove_n},period,K) {
  check(Number.isFinite(fill) && fill>=0 && fill<=1 && Number.isFinite(shift_nm),
    'Require fill in [0,1] and finite shift_nm')
  const n=K.length, ridge=epsilon(ridge_n), groove=epsilon(groove_n)
  function convolution(a,b) {
    return mat(n,n,(i,j)=>{
      const m=i-j
      if (!m) return add(scale(a,fill),scale(b,1-fill))
      if (fill===0 || fill===1) return Z
      const phi=-2*pi*m*((shift_nm%period)/period)
      return scale(mul(add(a,scale(b,-1)),[Math.cos(phi),Math.sin(phi)]),Math.sin(pi*m*fill)/(pi*m))
    })
  }
  const eps=convolution(ridge,groove)
  const normal=inverse(convolution(reciprocal(ridge),reciprocal(groove)))
  const longitudinal=inverse(eps)
  const A=mat(2*n,2*n,(i,j)=>{
    const x=K[i%n][i<n?0:1], y=K[j%n][j<n?0:1]
    return add(i===j?O:Z,scale(longitudinal[i%n][j%n],-x*y))
  })
  const B=mat(2*n,2*n,(i,j)=>{
    const u=i%n, v=j%n
    const x=i<n?-K[u][1]:K[u][0], y=j<n?-K[v][1]:K[v][0]
    const e=(i<n)===(j<n)?(i<n?normal:eps)[u][v]:Z
    return add(e,u===v?[-x*y,0]:Z)
  })
  return {A,B}
}

// Exponentiate a bounded short step. Convert to f=(E+g)/2,b=(E-g)/2
// and double by interface elimination to avoid growing evanescent products.
function slab({A,B},length) {
  const n=A.length, I=eye(n)
  const count=Math.max(0,Math.ceil(Math.log2(2*length*Math.max(norm(A),norm(B)))))
  check(count<=28,'Unresolved phase scale')
  const h=length*2**(-count)
  const G=mat(2*n,2*n,(i,j)=>{
    if ((i<n)===(j<n)) return Z
    const [x,y]=(i<n?A:B)[i%n][j%n]
    return [-h*y,h*x]
  })
  let F=eye(2*n), term=F
  for (let j=1;j<=16;j++) {
    term=map(product(G,term),z=>scale(z,1/j))
    F=sum(F,term)
  }
  function block(a,b) {
    return mat(n,n,(i,j)=>scale(add(add(F[i][j],scale(F[i][j+n],b)),
      add(scale(F[i+n][j],a),scale(F[i+n][j+n],a*b))),0.5))
  }
  const M=block(1,-1)
  let tb=inverse(block(-1,-1))
  let r=map(product(tb,block(-1,1)),z=>scale(z,-1))
  let t=sum(block(1,1),product(M,r)), rb=product(M,tb)
  for (let j=0;j<count;j++) {
    const H=inverse(sum(I,product(rb,r),-1))
    const P=product(H,t), Q=product(H,product(rb,tb))
    const R=sum(r,product(tb,product(r,P)))
    const T=product(tb,sum(tb,product(r,Q)))
    rb=sum(rb,product(t,Q))
    t=product(t,P)
    r=R
    tb=T
  }
  return {r,t,rb,tb,count}
}

const gram=M=>mat(2,2,(i,j)=>M.reduce((v,row)=>
  add(v,mul([row[i][0],-row[i][1]],row[j])),Z))

function exterior(n,K) {
  const N=K.length
  const q=K.map(([x,y])=>{
    const a=n*n-x*x-y*y
    check(Math.abs(a)>1e-12,'Grazing order unresolved')
    return a>0?[Math.sqrt(a),0]:[0,Math.sqrt(-a)]
  })
  const Y=mat(2*N,2*N,(i,j)=>{
    if (i%N!==j%N) return Z
    const k=K[i%N], z=q[i%N]
    return add(i===j?z:Z,scale(reciprocal(z),k[i<N?0:1]*k[j<N?0:1]))
  })
  return {n,q,Y}
}

module.exports=function conical({wavelength_nm:w,period_nm:P,angle_deg:a=0,azimuth_deg:phi=0,
  incident_n:n=1,substrate_n:ns=1,harmonics:H=4,layers,thickness_nm,fill,ridge_n,groove_n,shift_nm}) {
  check([w,P,n,ns].every(x=>Number.isFinite(x)&&x>0) && Number.isFinite(a) &&
    Math.abs(a)<90 && Number.isFinite(phi),'Require positive lengths, real ports and valid angles')
  check(Number.isInteger(H) && H>=0 && H<=12,'Use 0 to 12 harmonics')
  if (layers!==undefined) check([thickness_nm,fill,ridge_n,groove_n,shift_nm].every(v=>v===undefined),
    'Choose layers or a single profile')
  const profiles=layers===undefined?[{thickness_nm,fill,ridge_n,groove_n,shift_nm}]:layers
  const N=2*H+1, I=eye(2*N)
  check(Array.isArray(profiles) && profiles.length>0 && profiles.length<=32 &&
    profiles.length*N**3<=20000,'Reduce harmonic or layer budget')
  const angle=a*pi/180, az=(phi%360)*pi/180, c=Math.cos(az), s=Math.sin(az)
  const cos=Math.cos(angle), q0=n*cos, sx=n*Math.sin(angle)*c, sy=n*Math.sin(angle)*s
  const step=w/P, K=array(N,i=>[sx+(i-H)*step,sy])
  check((H+1)*step>Math.abs(sx)+Math.sqrt(Math.max(0,Math.max(n,ns)**2-sy*sy))+1e-12,
    'Increase harmonics to include propagating orders')
  const front=exterior(n,K), back=exterior(ns,K)
  const E0=mat(2*N,2,(i,j)=>i%N===H?[(i<N?[cos*c,-s]:[cos*s,c])[j],0]:Z)
  const rho=Array(profiles.length+1), through=[], doublings=[]
  rho[profiles.length]=product(inverse(sum(I,back.Y)),sum(I,back.Y,-1))
  for (let l=profiles.length-1;l>=0;l--) {
    const layer=profiles[l], d=layer.thickness_nm
    check(Number.isFinite(d)&&d>0,'Require positive thickness_nm')
    const L=slab(generator(layer,P,K),2*pi*d/w)
    doublings[l]=L.count
    const load=rho[l+1]
    through[l]=product(inverse(sum(I,product(L.rb,load),-1)),L.t)
    rho[l]=sum(L.r,product(L.tb,product(load,through[l])))
  }
  const boundary=sum(product(front.Y,sum(I,rho[0])),sum(I,rho[0],-1))
  let f=product(inverse(boundary),product(front.Y,sum(E0,E0)))
  const reflected=sum(product(sum(I,rho[0]),f),E0,-1)
  function flux(l) {
    const b=product(rho[l],f)
    return map(sum(gram(f),gram(b),-1),v=>scale(v,1/q0))
  }
  const power=[flux(0)]
  const layer_loss=through.map((T,l)=>{
    f=product(T,f)
    power.push(flux(l+1))
    return sum(power[l],power[l+1],-1)
  })
  const transmitted=product(sum(I,rho.at(-1)),f)
  const R=[0,0], T=[0,0], orders=[]
  K.forEach(([x,y],i)=>{
    const k=Math.hypot(x,y), sign=x*c+y*s<0?-1:1
    const cx=k===0?c:sign*x/k, cy=k===0?s:sign*y/k
    for (const side of ['R','T']) {
      const reflect=side==='R', port=reflect?front:back, q=port.q[i][0]
      if (!q) continue
      const E=reflect?reflected:transmitted, z=(reflect?-q:q)/port.n
      const jones=mat(2,2,(row,j)=>{
        const ex=E[i][j], ey=E[i+N][j]
        const v=row===0?scale(add(scale(ex,cx),scale(ey,cy)),1/z):
          add(scale(ex,-cy),scale(ey,cx))
        return scale(v,Math.sqrt(q/q0))
      })
      const power=array(2,j=>abs2(jones[0][j])+abs2(jones[1][j]))
      const total=reflect?R:T
      power.forEach((v,j)=>total[j]+=v)
      orders.push({m:i-H,side,direction:[x/port.n,y/port.n,z],
        p_axis:[cx*z,cy*z,-(cx*x+cy*y)/port.n],s_axis:[-cy,cx,0],jones,power})
    }
  })
  const layer_absorption=layer_loss.map(L=>[L[0][0][0],L[1][1][0]])
  let residual=eye(2)
  for (const order of orders) residual=sum(residual,gram(order.jones),-1)
  for (const L of layer_loss) residual=sum(residual,L,-1)
  const balance_norm=norm(residual)
  const A=array(2,j=>layer_absorption.reduce((v,row)=>v+row[j],0))
  const balance_error=array(2,j=>1-R[j]-T[j]-A[j])
  check(Number.isFinite(balance_norm) && balance_error.every(Number.isFinite),'Unresolved propagation')
  return {R,T,A,orders,layer_absorption,layer_loss,balance_norm,balance_error,harmonics:H,doublings,
    incident:{direction:[sx/n,sy/n,cos],p_axis:[cos*c,cos*s,-Math.sin(angle)],s_axis:[-s,c,0]},
    warnings:['harmonic_refinement_required']}
}
