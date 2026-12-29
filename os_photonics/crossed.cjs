'use strict'

// Dense algebra adapted from lattice.cjs. Complex matrices use interleaved real and imaginary columns.
const array = (n,f) => Array.from({length:n},(_,i) => f(i))
const matrix = (n,m=n) => array(n,() => new Float64Array(2*m))
const eye = n => {
  const I = matrix(n)
  for (let i=0; i<n; i++) I[i][2*i] = 1
  return I
}
const pi = Math.PI
const abs2 = ([x,y]) => x*x+y*y

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

function product(a,b) {
  const out = matrix(a.length,b[0].length/2)
  for (let i=0; i<a.length; i++) {
    const row = out[i]
    for (let j=0; j<b.length; j++) {
      const x = a[i][2*j], y = a[i][2*j+1]
      if (x===0 && y===0) continue
      const v = b[j]
      for (let k=0; k<v.length; k+=2) {
        row[k] += x*v[k]-y*v[k+1]
        row[k+1] += x*v[k+1]+y*v[k]
      }
    }
  }
  return out
}

// a + (x+iy)b
function combine(a,b,x=1,y=0) {
  return a.map((row,i) => {
    const out = row.slice()
    for (let j=0; j<row.length; j+=2) {
      out[j] += x*b[i][j]-y*b[i][j+1]
      out[j+1] += x*b[i][j+1]+y*b[i][j]
    }
    return out
  })
}

// Pivoted elimination for one or more right hand sides.
function solve(a,b) {
  const n = a.length, width = 2*n+b[0].length
  const rows = a.map((v,i) => {
    const row = new Float64Array(width)
    row.set(v)
    row.set(b[i],2*n)
    return row
  })
  for (let i=0; i<n; i++) {
    const col = 2*i
    let pivot = i, best = 0
    for (let j=i; j<n; j++) {
      const norm = rows[j][col]**2+rows[j][col+1]**2
      if (norm>best) { best=norm; pivot=j }
    }
    check(best>1e-26 && Number.isFinite(best),'Unresolved modal system, change discretization')
    const row = rows[pivot]
    rows[pivot] = rows[i]
    rows[i] = row
    const u = row[col]/best, v = -row[col+1]/best
    for (let k=col+2; k<width; k+=2) {
      const real = row[k]*u-row[k+1]*v
      row[k+1] = row[k]*v+row[k+1]*u
      row[k] = real
    }
    for (let j=0; j<n; j++) {
      if (j===i) continue
      const r = rows[j], x = r[col], y = r[col+1]
      if (x===0 && y===0) continue
      for (let k=col+2; k<width; k+=2) {
        r[k] -= x*row[k]-y*row[k+1]
        r[k+1] -= x*row[k+1]+y*row[k]
      }
    }
  }
  return rows.map(row => row.slice(2*n))
}

function permittivity(n) {
  if (Number.isFinite(n)) n = [n,0]
  check(Array.isArray(n) && n.length===2 && n.every(Number.isFinite) &&
    n[0]>0 && n[1]>=0,'Expected passive index n or [n,k]')
  const [r,k] = n
  return [r*r-k*k,2*r*k]
}

function sinc(m,n) {
  if (m===0) return 1
  if (m%n===0) return 0
  const x = pi*m/n
  return Math.sin(x)/x
}

// State [E,g], g=(Hy,-Hx) in vacuum impedance units. The positive
// propagation branch satisfies g = (q I + K K^T/q) E.
function exterior(index,orders) {
  const N = orders.length
  const Y = matrix(2*N)
  const q = orders.map(({K},i) => {
    const t = index**2-K[0]**2-K[1]**2
    check(Math.abs(t)>1e-12,'Exterior grazing order unresolved')
    const root = Math.sqrt(Math.abs(t)), component = t>0 ? 0 : 1
    for (let a=0; a<2; a++) for (let b=0; b<2; b++) {
      Y[i+a*N][2*(i+b*N)+component] = (a===b ? root : 0)+Math.sign(t)*K[a]*K[b]/root
    }
    return t>0 ? [root,0] : [0,root]
  })
  return {Y,q}
}

const times=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const add=([a,b],[c,d])=>[a+c,b+d]
const scale=([a,b],s)=>[a*s,b*s]
const inv=z=>[z[0]/abs2(z),-z[1]/abs2(z)]
function read(row,col) { return [row[2*col],row[2*col+1]] }

// Fourier coefficient of a single pixel indicator on the centered period.
function pixel(i,n,m,shift) {
  const phi=-2*pi*m*((i+0.5)/n-0.5+shift)
  return scale([Math.cos(phi),Math.sin(phi)],sinc(m,n)/n)
}

// At fixed y, apply the inverse rule to epsilon Ex across the row.
// Integrate the resulting matrix in y using the direct rule. Transpose
// the material layout and exchange harmonic labels for epsilon Ey.
function crossedRule(rows,H,orders,normalShift,tangentShift,axis,invert) {
  const N=orders.length, count=2*H+1
  const blocks=rows.map(row=>{
    const values=row.map(z=>invert?inv(z):z)
    const coeff=array(2*count-1,i=>values.reduce((v,z,x)=>
      add(v,times(z,pixel(x,row.length,i-count+1,normalShift))),[0,0]))
    const C=matrix(count)
    for (let i=0;i<count;i++) for (let j=0;j<count;j++)
      C[i].set(coeff[i-j+count-1],2*j)
    return invert?solve(C,eye(count)):C
  })
  const result=matrix(N)
  const cache=new Map()
  orders.forEach((u,i)=>orders.forEach((v,j)=>{
    const a=u[axis]+H, b=v[axis]+H
    const m=axis==='m'?u.n-v.n:u.m-v.m
    const key=a+','+b+','+m
    if (!cache.has(key)) cache.set(key,blocks.reduce((z,C,y)=>
      add(z,times(read(C[a],b),pixel(y,rows.length,m,tangentShift))),[0,0]))
    result[i].set(cache.get(key),2*j)
  }))
  return result
}

function medium(rows,orders,H,dx,dy) {
  const N=orders.length
  const columns=array(rows[0].length,x=>rows.map(row=>row[x]))
  const X=crossedRule(rows,H,orders,dx,dy,'m',true)
  const Y=crossedRule(columns,H,orders,dy,dx,'n',true)
  const Z=crossedRule(rows,H,orders,dx,dy,'m',false)
  const inverse=solve(Z,eye(N))
  const A=eye(2*N), B=matrix(2*N)
  for (let i=0;i<2*N;i++) {
    const u=i%N, a=i<N?0:1, x=orders[u].K
    B[i].set((a?Y:X)[u],2*N*a)
    for (let j=0;j<2*N;j++) {
      const v=j%N, b=j<N?0:1, y=orders[v].K
      const k=x[a]*y[b]
      A[i][2*j]-=k*inverse[u][2*v]
      A[i][2*j+1]-=k*inverse[u][2*v+1]
      if (u===v) B[i][2*j]-=(a===b?1:-1)*x[1-a]*y[1-b]
    }
  }
  return {A,B}
}

function norm(M) {
  let z=0
  for (const row of M) {
    let s=0
    for (let i=0;i<row.length;i+=2) s+=Math.hypot(row[i],row[i+1])
    z=Math.max(z,s)
  }
  return z
}
const half=M=>M.map(row=>row.map(v=>v/2))

// Mirror symmetry in z gives one reflection and one transmission block
// for identical auxiliary ports f,b=(E±g)/2. A [2/2] Pade step on
// d(E,g)/d(k0 z) = i (A g,B E) gives t-r and t+r separately.
function propagate({A,B},depth,extra) {
  const I=eye(A.length)
  const count=Math.max(0,Math.ceil(Math.log2(64*depth*Math.max(norm(A),norm(B)))))+extra
  check(count<=32,'Excess phase range')
  const h=depth*2**(-count)
  function step(X,Y) {
    const U=combine(I,product(X,Y),-h*h/12)
    return solve(combine(U,X,0,-h/2),combine(U,X,0,h/2))
  }
  const minus=step(A,B), plus=step(B,A)
  let r=half(combine(plus,minus,-1)), t=half(combine(plus,minus))
  for (let i=0;i<count;i++) {
    const P=solve(combine(I,product(r,r),-1),t)
    r=combine(r,product(t,product(r,P)))
    t=product(t,P)
  }
  return {r,t,count}
}

module.exports=function crossed({wavelength_nm:w,period_nm:px,period_y_nm:py=px,
  thickness_nm:d,indices,shift_x_nm:dx=0,shift_y_nm:dy=0,incident_n:ni=1,substrate_n:ns=1,
  angle_deg:angle=0,azimuth_deg:phi=0,harmonics:H=1,extra_doublings:extra=0}) {
  check([w,px,py,d,ni,ns].every(v=>Number.isFinite(v)&&v>0) &&
    [angle,phi,dx,dy].every(Number.isFinite) && Math.abs(angle)<90,'Invalid lengths, ports or angles')
  check(Number.isInteger(H) && H>=1 && H<=4 && Number.isInteger(extra) && extra>=0 && extra<=4,
    'Use 1..4 harmonics and 0..4 extra doublings')
  check(Array.isArray(indices) && Array.isArray(indices[0]) && indices[0].length &&
    indices.length<=128 && indices[0].length<=128 &&
    indices.every(row=>Array.isArray(row)&&row.length===indices[0].length),'Expected rectangular indices[y][x]')
  const rows=indices.map(row=>row.map(permittivity))
  const theta=angle*pi/180, c=Math.cos((phi%360)*pi/180), s=Math.sin((phi%360)*pi/180)
  const sx=ni*Math.sin(theta)*c, sy=ni*Math.sin(theta)*s, q0=ni*Math.cos(theta)
  const size=2*H+1, N=size*size, central=(N-1)/2, I=eye(2*N)
  const orders=array(N,i=>{
    const m=i%size-H, n=Math.floor(i/size)-H
    return {m,n,K:[sx+m*w/px,sy+n*w/py]}
  })
  const near=(x,g)=>Math.abs(x-g*Math.round(x/g))
  const outside=(x,g)=>Math.abs(x)>=(H+1)*g?near(x,g):(H+1)*g-Math.abs(x)
  check(Math.min(Math.hypot(outside(sx,w/px),near(sy,w/py)),
    Math.hypot(near(sx,w/px),outside(sy,w/py)))>Math.max(ni,ns)+1e-12,
    'Increase harmonics to cover all propagating orders')
  const front=exterior(ni,orders), back=exterior(ns,orders)
  const {r,t,count}=propagate(medium(rows,orders,H,(dx%px)/px,(dy%py)/py),2*pi*d/w,extra)
  const load=solve(combine(I,back.Y),combine(I,back.Y,-1))
  const through=solve(combine(I,product(r,load),-1),t)
  const rho=combine(r,product(t,product(load,through)))
  const input=matrix(2*N,2)
  input[central].set([Math.cos(theta)*c,0,-s,0])
  input[central+N].set([Math.cos(theta)*s,0,c,0])
  const f=solve(combine(product(front.Y,combine(I,rho)),combine(I,rho,-1)),
    product(front.Y,combine(input,input)))
  const reflected=combine(product(combine(I,rho),f),input,-1)
  const transmitted=product(combine(I,load),product(through,f))
  const R=[0,0], T=[0,0], spectrum=[]
  const loss=[[[1,0],[0,0]],[[0,0],[1,0]]]
  orders.forEach(({m,n,K:[x,y]},i)=>{
    const k=Math.hypot(x,y), sign=x*c+y*s<0?-1:1
    const cx=k===0?c:sign*x/k, cy=k===0?s:sign*y/k
    for (const side of ['R','T']) {
      const reflect=side==='R', q=(reflect?front:back).q[i][0]
      if (q===0) continue
      const index=reflect?ni:ns, z=(reflect?-q:q)/index
      const field=reflect?reflected:transmitted
      const jones=array(2,u=>array(2,v=>{
        const X=read(field[i],v), Y=read(field[i+N],v)
        const value=u?add(scale(X,-cy),scale(Y,cx)):scale(add(scale(X,cx),scale(Y,cy)),1/z)
        return scale(value,Math.sqrt(q/q0))
      }))
      const power=array(2,j=>abs2(jones[0][j])+abs2(jones[1][j]))
      power.forEach((p,j)=>{(reflect?R:T)[j]+=p})
      for (const row of jones) for (let a=0;a<2;a++) for (let b=0;b<2;b++)
        loss[a][b]=add(loss[a][b],times([-row[a][0],row[a][1]],row[b]))
      spectrum.push({m,n,side,direction:[x/index,y/index,z],
        p_axis:[cx*z,cy*z,-(cx*x+cy*y)/index],s_axis:[-cy,cx,0],jones,power})
    }
  })
  const A=[loss[0][0][0],loss[1][1][0]]
  const minimum_loss=(A[0]+A[1])/2-Math.hypot((A[0]-A[1])/2,...loss[0][1])
  check(Number.isFinite(minimum_loss) && minimum_loss>=-1e-7,'Unresolved passive response')
  const incident={direction:[sx/ni,sy/ni,q0/ni],s_axis:[-s,c,0],
    p_axis:[c*q0/ni,s*q0/ni,-Math.sin(theta)]}
  return {R,T,A,loss,minimum_loss,incident,orders:spectrum,harmonics:H,doublings:count,
    warnings:['harmonic_refinement_required','loss_from_flux_deficit']}
}
