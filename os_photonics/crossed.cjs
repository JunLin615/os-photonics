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
function pixel(i,n,m,shift,partition) {
  if (partition) return moment(-m,partition[i])
  const phi=-2*pi*m*((i+0.5)/n-0.5+shift)
  return scale([Math.cos(phi),Math.sin(phi)],sinc(m,n)/n)
}

// At fixed y, apply the inverse rule to epsilon Ex across the row.
// Integrate the resulting matrix in y using the direct rule. Transpose
// the material layout and exchange harmonic labels for epsilon Ey.
function crossedRule(rows,H,orders,normalShift,tangentShift,axis,invert,partition={}) {
  const {x:normal,y:tangent}=axis==='m'?partition:{x:partition.y,y:partition.x}
  const N=orders.length, count=2*H+1
  const blocks=rows.map(row=>{
    const values=row.map(z=>invert?inv(z):z)
    const coeff=array(2*count-1,i=>values.reduce((v,z,x)=>
      add(v,times(z,pixel(x,row.length,i-count+1,normalShift,normal))),[0,0]))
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
      add(z,times(read(C[a],b),pixel(y,rows.length,m,tangentShift,tangent))),[0,0]))
    result[i].set(cache.get(key),2*j)
  }))
  return {operator:result,blocks}
}

// Matrix geometric mean of positive Hermitian operators. Coupled
// arithmetic/harmonic iteration preserves inversion covariance.
function geometric(A,B) {
  const left=A,right=B
  const I=eye(A.length)
  for (let j=0;j<24;j++) {
    const next=half(combine(A,B))
    if (norm(combine(A,B,-1))<1e-12*norm(next)) {
      const error=norm(combine(product(next,solve(left,next)),right,-1))
      check(error<=1e-9*norm(right),'Unresolved dual factorization residual')
      return next
    }
    B=solve(half(combine(solve(A,I),solve(B,I))),I)
    A=next
  }
  throw new RangeError('Unresolved dual factorization')
}
function transverse(rows,orders,H,dx,dy,dual,partition) {
  const N=orders.length
  const columns=array(rows[0].length,x=>rows.map(row=>row[x]))
  let {operator:X,blocks:xBlocks}=crossedRule(rows,H,orders,dx,dy,'m',true,partition)
  let {operator:Y,blocks:yBlocks}=crossedRule(columns,H,orders,dy,dx,'n',true,partition)
  if (dual) {
    // Interchange normal and tangential axes and invert the reciprocal
    // medium operator. For an invariant stripe this gives X,Y exactly.
    const reciprocal=m=>m.map(r=>r.map(inv))
    const U=solve(crossedRule(reciprocal(columns),H,orders,dy,dx,'n',true,partition).operator,eye(N))
    const V=solve(crossedRule(reciprocal(rows),H,orders,dx,dy,'m',true,partition).operator,eye(N))
    X=geometric(X,U)
    Y=geometric(Y,V)
  }
  return {X,Y,xBlocks,yBlocks}
}

// Static condensation of omitted longitudinal transverse fields.
// With U the unit high-order wavevectors, constrain U*D_high=0 and
// retain E_high=U a. The Schur complement preserves Hermitian symmetry.
function condense(rows,dx,dy,dual,tail) {
  const {all,low,high,unit,h}=tail
  const {X,Y}=transverse(rows,all,h,dx,dy,dual)
  const N=low.length,J=high.length
  const C=matrix(J),D=matrix(J,2*N),F=matrix(2*N,J),G=matrix(2*N)
  for (const [a,M] of [X,Y].entries()) {
    high.forEach((i,r)=>{
      high.forEach((j,s)=>{
        for (const b of [0,1]) C[r][2*s+b]+=unit[r][a]*M[i][2*j+b]*unit[s][a]
      })
      low.forEach((j,s)=>{
        D[r].set(scale(read(M[i],j),unit[r][a]),2*(s+a*N))
        F[s+a*N].set(scale(read(M[j],i),unit[r][a]),2*r)
      })
    })
    low.forEach((i,r)=>low.forEach((j,s)=>G[r+a*N].set(read(M[i],j),2*(s+a*N))))
  }
  const correction=solve(C,D)
  const residual=norm(combine(product(C,correction),D,-1))/Math.max(1,norm(D))
  check(residual<1e-9,'Unresolved longitudinal elimination')
  return {operator:combine(G,product(F,correction),-1),residual}
}

function medium(rows,orders,H,dx,dy,dual,tail,partition) {
  const N=orders.length
  const {operator:Z}=crossedRule(rows,H,orders,dx,dy,'m',false,partition)
  const inverse=solve(Z,eye(N))
  if (tail) {
    const {operator,residual}=condense(rows,dx,dy,dual,tail)
    const zero=matrix(N)
    const {A,B}=operators(orders,zero,zero,inverse)
    return {A,B:combine(B,operator),residual}
  }
  const {X,Y,xBlocks,yBlocks}=transverse(rows,orders,H,dx,dy,dual,partition)
  return {...operators(orders,X,Y,inverse),X,Y,Z,inverse,xBlocks,yBlocks}
}

// Maxwell block assembly is common to both transverse discretizations.
function operators(orders,X,Y,inverse) {
  const N=orders.length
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

// Represent the staggered finite-difference stencil in its discrete Bloch
// basis, without Fourier material factorization. Ex at (center,edge) and
// Ey at (edge,center) average two adjacent cells. Ez averages four.
function staggered(rows,orders,nx,ny,dx,dy) {
  const material=(i,j)=>{
    const y=Math.floor((j+ny)%ny*rows.length/ny)
    const x=Math.floor((i+nx)%nx*rows[0].length/nx)
    return rows[y][x]
  }
  function coefficient(ax,ay) {
    const sites=[]
    for (let j=0;j<ny;j++) for (let i=0;i<nx;i++) {
      let e=[0,0]
      for (let a=0;a<=ax;a++) for (let b=0;b<=ay;b++) e=add(e,material(i-a,j-b))
      sites.push({x:(i+(1-ax)/2)/nx-0.5+dx,y:(j+(1-ay)/2)/ny-0.5+dy,
        value:scale(e,1/((1+ax)*(1+ay)))})
    }
    const C=matrix(orders.length), cache=new Map()
    orders.forEach((a,i)=>orders.forEach((b,j)=>{
      const u=a.m-b.m, v=a.n-b.n, key=u+','+v
      if (!cache.has(key)) {
        let e=[0,0]
        for (const {x,y,value} of sites) {
          const phi=-2*pi*(u*x+v*y)
          e=add(e,times(value,[Math.cos(phi),Math.sin(phi)]))
        }
        cache.set(key,scale(e,1/(nx*ny)))
      }
      C[i].set(cache.get(key),2*j)
    }))
    return C
  }
  return operators(orders,coefficient(0,1),coefficient(1,0),
    solve(coefficient(1,1),eye(orders.length)))
}

module.exports=function crossed(request) {
  const {mirror_harmonics:mirror,mirror_elements:elements,staggered_grid:grid,staggered_audit:audit=false,nearfield,receiver,beam,coherent,static_cell,...base}=request
  check(typeof audit==='boolean' && (!audit || grid!==undefined),'Audit needs a staggered grid')
  if (base.longitudinal_harmonics!==undefined)
    check(grid===undefined && beam===undefined,'Use longitudinal enrichment without staggered_grid or beam')
  if (beam!==undefined)
    check(grid===undefined && nearfield===undefined && receiver===undefined &&
      (base.angle_deg??0)===0 && (base.azimuth_deg??0)===0,
      'Use a normal beam without receiver, nearfield or staggered_grid')
  if (coherent!==undefined)
    check(grid===undefined && beam===undefined && receiver===undefined && nearfield===undefined,
      'Use coherent drives separately from single-input diagnostics')
  check(base.staggered_order===undefined ||
    (grid!==undefined && [2,4].includes(base.staggered_order)),
    'Use staggered_order 2 or 4 only with a staggered grid')
  const probe=base.staggered_probe
  if (probe!==undefined) {
    check(probe && Array.isArray(grid) && !audit && (base.angle_deg??0)===0 &&
      Object.keys(probe).every(k=>['axis','exact_first','material_count'].includes(k)) &&
      ['x','y'].includes(probe.axis) && typeof probe.exact_first==='boolean',
      'Use a normal staggered grid, axis x or y, boolean exact_first and no staggered_audit')
    const u=probe.axis==='x'?0:1,count=probe.material_count??grid[u]
    const profiles=base.layers??[base]
    check(grid[u]>=3 && Number.isInteger(count) && count>=grid[u] && count<=128 &&
      Array.isArray(profiles) && profiles.length===1 && profiles.every(l=>Array.isArray(l?.indices?.[0]) &&
        count%(u===0?l.indices[0].length:l.indices.length)===0),
      'Require one slab, both first orders and aligned material_count from grid size to 128')
  }
  if (Array.isArray(base.layers??[base]) &&
      (base.layers??[base]).some(l=>l?.widths_x_nm!==undefined || l?.widths_y_nm!==undefined))
    check([grid,nearfield,static_cell,mirror,elements,base.longitudinal_harmonics].every(v=>v===undefined),
      'Unequal widths require Fourier far fields without static, mirror or tail controls')
  if (base.exterior_fields!==undefined)
    check(typeof base.exterior_fields==='boolean' && [grid,beam,coherent].every(v=>v===undefined),
      'Exterior fields require a single Fourier illumination')
  if (base.incident_K!==undefined) {
    const K=base.incident_K
    check(Array.isArray(K) && K.length===2 && K.every(Number.isFinite) &&
      [grid,beam,receiver,static_cell,nearfield,coherent,mirror,elements,base.angle_deg,
       base.azimuth_deg,base.exterior_fields].every(v=>v===undefined),
      'Use incident_K alone for tangential field transfer')
    return run(base)
  }
  const result=run({...base,nearfield,coherent})
  if (mirror!==undefined || elements!==undefined) {
    check(mirror===undefined || elements===undefined,'Choose a single mirror control')
    check([grid,nearfield,beam,receiver,static_cell,coherent].every(v=>v===undefined),
      'Use the mirror control separately from other diagnostics')
    if (elements!==undefined) {
      const {size,consistent=1,spectral_curl}=elements??{}
      check(Number.isInteger(size) && size%2===0 && size>=4 && size<=12 &&
        Number.isFinite(consistent) && consistent>=0 && consistent<=1 &&
        (spectral_curl===undefined || ['x','y','xy'].includes(spectral_curl)) &&
        Object.keys(elements).every(k=>['size','consistent','spectral_curl'].includes(k)),
        'Use mirror_elements with even size 4..12 and consistent mass fraction in [0,1], optional spectral_curl x, y or xy')
      result.mirror=mirrorSlab(base,size/2,{size,consistent,...(spectral_curl?{spectral_curl}:{})})
    } else result.mirror=mirrorSlab(base,mirror)
  }
  if (static_cell!==undefined)
    result.static_cell=require('./crossedstatic.cjs')(static_cell,base,result)
  if (beam!==undefined) result.beam=require('./crossedbeam.cjs')(beam,base,result,run)
  if (grid!==undefined) {
    const trial=run(base,grid)
    const orders=result.orders.map(o=>{
      const z=trial.orders.find(p=>p.m===o.m && p.n===o.n && p.side===o.side)
      check(z,'Discrete and continuum propagation sets differ')
      const sign=z.s_axis.reduce((t,a,j)=>t+a*o.s_axis[j],0)<0?-1:1
      const J=o.jones.flat(2)
      const jones_change=Math.hypot(...z.jones.flat(2).map((v,i)=>sign*v-J[i]))
      return {...z,comparison_sign:sign,jones_change,direction_change:Math.hypot(...z.direction.map((v,i)=>v-o.direction[i]))}
    })
    check(orders.length===trial.orders.length,'Discrete and continuum propagation sets differ')
    const {R,T,A,incident,minimum_loss}=trial
    const delta=(a,b)=>a.map((v,j)=>v-b[j])
    result.staggered={grid,curl_order:base.staggered_order??2,R,T,A,incident,minimum_loss,orders,
      layer_loss:trial.layer_loss,layer_absorption:trial.layer_absorption,layer_balance_norm:trial.layer_balance_norm,
      power_delta:{R:delta(R,result.R),T:delta(T,result.T),A:delta(A,result.A)},
      max_jones_change:Math.max(...orders.map(o=>o.jones_change)),
      max_direction_change:Math.max(...orders.map(o=>o.direction_change)),
      warnings:['discrete_port_basis','grid_refinement_required','shared_axial_propagator']}
    if (probe!==undefined) {
      result.staggered.probe=trial.probe
      result.staggered.warnings.push('hybrid_symbol_or_material_projection')
    }
    if(audit) {
      const width=2*(base.harmonics??1)+1
      check(grid.every(n=>n>=width),'Audit grid must contain full harmonic square')
      // Cross two independent switches on identical retained orders.
      const curls=run(base,grid,{curl:true,sites:false})
      const sites=run(base,grid,{curl:false,sites:true})
      const both=grid.every(n=>n===width)?trial:run(base,grid,{curl:true,sites:true})
      const values={}
      for(const name of ['R','T','A']){
        const f=result[name],c=curls[name],s=sites[name],b=both[name]
        values[name]={reference:f,curl_only:c,sites_only:s,both:b,full:trial[name],
          curl_delta:delta(c,f),sites_delta:delta(s,f),
          interaction:delta(delta(b,c),delta(s,f)),support_delta:delta(trial[name],b)}
      }
      result.staggered.audit={width,...values}
    }
  }
  if (receiver!==undefined) {
    check(receiver && typeof receiver==='object','Invalid receiver')
    result.receiver=collect(receiver,result,base)
  }
  return result
}

// Compare a fixed laboratory aperture with the discrete port directions.
// The comparison keeps m,n labels even when their angular membership flips.
function collect({axis,na,stokes=[1,0,0,0],compare_harmonics:h}={},result,base) {
  check(Array.isArray(axis) && axis.length===3 && axis.every(Number.isFinite) &&
    Math.abs(Math.hypot(...axis)-1)<1e-12 && axis[2]!==0,'Require unit receiver axis with nonzero z')
  const side=axis[2]>0?'T':'R'
  const index=(side==='T'?base.substrate_n:base.incident_n)??1
  check(Number.isFinite(na) && na>=0 && na<=index,'Invalid receiver NA')
  check(Array.isArray(stokes) && stokes.length===4 && stokes.every(Number.isFinite) &&
    stokes[0]===1 && Math.hypot(...stokes.slice(1))<=1+1e-14,'Expected unit Stokes vector')
  const [,Q,U,V]=stokes, half_angle_rad=Math.asin(na/index)
  function measure(orders) {
    const [x,y,z]=axis
    return orders.filter(o=>o.side===side).map(({m,n,direction,jones})=>{
      const [a,b,c]=direction
      const separation=Math.atan2(Math.hypot(y*c-z*b,z*a-x*c,x*b-y*a),a*x+b*y+c*z)
      const margin_rad=half_angle_rad-separation
      let power=0
      for (const [p,s] of jones) {
        power+=((1+Q)*abs2(p)+(1-Q)*abs2(s))/2+
          U*(p[0]*s[0]+p[1]*s[1])-V*(p[0]*s[1]-p[1]*s[0])
      }
      return {m,n,power,margin_rad,accepted:margin_rad>=-1e-14}
    })
  }
  const orders=measure(result.orders)
  const sum=(rows,f)=>rows.reduce((s,o)=>s+f(o),0)
  const collected=sum(orders,o=>o.accepted?o.power:0)
  const missed=sum(orders,o=>o.accepted?0:o.power)
  const response={side,axis,na,stokes,half_angle_rad,collected,missed,orders,
    min_edge_distance_rad:orders.length?Math.min(...orders.map(o=>Math.abs(o.margin_rad))):null}
  function compareOrders(other) {
    const rows=measure(other)
    let same_mask=0, absolute_power_change=0
    const switches=[]
    for (const o of orders) {
      const p=rows.find(v=>v.m===o.m && v.n===o.n)
      check(p,'Inconsistent receiver order sets')
      if (o.accepted) {
        same_mask+=p.power
        absolute_power_change+=Math.abs(p.power-o.power)
      }
      if (o.accepted!==p.accepted) switches.push(p)
    }
    const total=sum(rows,o=>o.accepted?o.power:0)
    return {collected:total,power_delta:same_mask-collected,absolute_power_change,
      direction_delta:total-same_mask,switches}
  }
  if (result.staggered) response.staggered=compareOrders(result.staggered.orders)
  if (h!==undefined) {
    check(Number.isInteger(h) && h>result.harmonics && h<=2,'Compare H=1 with H=2')
    response.refinement={harmonics:h,...compareOrders(run({...base,harmonics:h}).orders)}
  }
  return response
}

// Net axial flux as a Hermitian form on the two incident columns.
function flux(f,b,q0) {
  return array(2,i=>array(2,j=>{
    let x=0,y=0
    for (const [field,sign] of [[f,1],[b,-1]]) for (const row of field) {
      const [u,v]=read(row,i), [s,t]=read(row,j)
      x+=sign*(u*s+v*t)
      y+=sign*(u*t-v*s)
    }
    return [x/q0,y/q0]
  }))
}

function run(request,grid,hybrid,output) {
  const {wavelength_nm:w,period_nm:px,period_y_nm:py=px,
  nearfield,layers,incident_n:ni=1,substrate_n:ns=1,
  angle_deg:angle=0,azimuth_deg:phi=0,harmonics:H=1,extra_doublings:extra=0}=request
  check([w,px,py,ni,ns].every(v=>Number.isFinite(v)&&v>0) &&
    [angle,phi].every(Number.isFinite) && Math.abs(angle)<90,'Invalid lengths, ports or angles')
  check(Number.isInteger(H) && H>=1 && H<=4 && Number.isInteger(extra) && extra>=0 && extra<=4,
    'Use 1..4 harmonics and 0..4 extra doublings')
  const keys=['thickness_nm','shift_x_nm','shift_y_nm','indices','widths_x_nm','widths_y_nm']
  if (layers!==undefined) {
    check(Array.isArray(layers) && layers.length>0 && layers.length<=12 &&
      layers.length*(2*H+1)**6<=600000,'Reduce layer or harmonic budget')
    check(keys.every(k=>request[k]===undefined),'Choose a flat profile or layers')
    check(layers.every(l=>l && Object.keys(l).every(k=>keys.includes(k))),
      'Set common periods and optical parameters at top level')
  }
  const volume=nearfield?.volume
  if (volume?.corner_nm!==undefined || volume?.stack_shape!==undefined)
    check(layers && volume.stack_shape!==undefined,'Common volume requires layers and stack_shape')
  const profiles=(layers??[request]).map(({indices,thickness_nm:d,shift_x_nm:dx=0,shift_y_nm:dy=0,widths_x_nm,widths_y_nm})=>{
    check([d,dx,dy].every(Number.isFinite) && d>0,'Invalid thickness or displacement')
    check(Array.isArray(indices) && Array.isArray(indices[0]) && indices[0].length &&
      indices.length<=128 && indices[0].length<=128 &&
      indices.every(row=>Array.isArray(row)&&row.length===indices[0].length),'Expected rectangular indices[y][x]')
    function partition(widths,n,period,shift) {
      if (widths===undefined) return
      check(Array.isArray(widths) && widths.length===n && widths.every(w=>Number.isFinite(w)&&w>0)
        && Math.abs(widths.reduce((a,b)=>a+b,0)/period-1)<1e-12,
        'Positive widths must span the specified period')
      let start=shift%period/period-0.5
      return widths.map(w=>{
        const width=w/period,mid=start+width/2
        start+=width
        return {width,mid}
      })
    }
    const x=partition(widths_x_nm,indices[0].length,px,dx)
    const y=partition(widths_y_nm,indices.length,py,dy)
    return {d,dx,dy,indices,partition:{x,y},rows:indices.map(row=>row.map(permittivity))}
  })
  const dual=request.factorization==='dual_mean'
  check(dual || request.factorization===undefined || request.factorization==='crossed',
    'Use crossed or dual_mean factorization')
  if (dual) check(nearfield===undefined &&
    profiles.every(p=>p.rows.every(row=>row.every(e=>e[1]===0))),
    'Dual mean requires real dielectric layers and far-field outputs')
  const {d,dx,dy,indices,rows}=profiles[0]
  let theta=angle*pi/180, c=Math.cos((phi%360)*pi/180), s=Math.sin((phi%360)*pi/180)
  let sx=ni*Math.sin(theta)*c, sy=ni*Math.sin(theta)*s, q0=ni*Math.cos(theta)
  if (request.incident_K) [sx,sy]=request.incident_K
  const size=2*H+1
  if (grid!==undefined) check(Array.isArray(grid) && grid.length===2 &&
    grid.every(v=>Number.isInteger(v) && v>0) && grid[0]*grid[1]<=36 &&
    profiles.every(p=>grid[0]%p.rows[0].length===0 && grid[1]%p.rows.length===0 &&
      [(p.dx-dx)/px*grid[0],(p.dy-dy)/py*grid[1]].every(v=>Math.abs(v-Math.round(v))<1e-9)),
    'Use staggered_grid [Nx,Ny] with <=36 cells aligned to the pixels')
  const [gx,gy]=grid??[size,size]
  const [nx,ny]=hybrid?[size,size]:[gx,gy], N=nx*ny
  const curl=hybrid?hybrid.curl:!!grid
  if (grid) check(Math.abs(sx)<nx*w/(2*px) && Math.abs(sy)<ny*w/(2*py),
    'Incident wave outside grid Nyquist band')
  const central=Math.floor(nx/2)+nx*Math.floor(ny/2), I=eye(2*N)
  // Both curls and both exterior admittances use one Bloch symbol.
  // (9/8) D_h - (1/8) D_3h cancels the O(h²) centered-difference
  // term. Site averaging and the finite transverse basis are unchanged.
  const symbol=(x,h)=>{
    if (!curl) return x
    const u=Math.sin(pi*h*x/w)
    const second=w*u/(pi*h)
    return request.staggered_order===4?second*(1+u*u/6):second
  }
  // An optional control at fixed support. Replace the transverse
  // first-order symbol in the stack and both exterior loads together.
  const probe=grid?request.staggered_probe:undefined
  const axis=probe?.axis==='x'?0:1,dim=[gx,gy]
  let diagnostic
  if (probe) {
    const period=[px,py][axis],exact=w/period,discrete=symbol(exact,period/dim[axis])
    const exterior=Math.max(ni,ns)
    check(Math.min(exact,discrete)>exterior+1e-10,
      'First axial pair must be evanescent in both discrete and continuous exterior media')
    const decay=K=>[ni,ns].map(n=>2*pi/w*Math.sqrt(K*K-n*n))
    if (probe.material_count!==undefined) dim[axis]=probe.material_count
    diagnostic={...probe,material_count:dim[axis],discrete_k_over_k0:discrete,exact_k_over_k0:exact,
      discrete_decay_per_nm:decay(discrete),exact_decay_per_nm:decay(exact)}
  }
  const orders=array(N,i=>{
    const m=i%nx-Math.floor(nx/2), n=Math.floor(i/nx)-Math.floor(ny/2)
    const K=[symbol(sx+m*w/px,px/gx),symbol(sy+n*w/py,py/gy)]
    if (probe?.exact_first && Math.abs(axis===0?m:n)===1)
      K[axis]=axis===0?m*w/px:n*w/py
    return {m,n,K}
  })
  const near=(x,g)=>Math.abs(x-g*Math.round(x/g))
  const outside=(x,g,count)=>Math.abs(x)>=Math.ceil(count/2)*g?near(x,g):Math.ceil(count/2)*g-Math.abs(x)
  check(Math.min(Math.hypot(outside(sx,w/px,nx),near(sy,w/py)),
    Math.hypot(near(sx,w/px),outside(sy,w/py,ny)))>Math.max(ni,ns)+1e-12,
    'Increase order or grid coverage')
  if (curl) {
    // The port modes use the same discrete curl symbol as the interior.
    // Preserve the incident p,s sign convention for negative angles.
    sx=orders[central].K[0]
    sy=orders[central].K[1]
    const norm=Math.hypot(sx,sy)
    if (norm) {
      c=Math.sign(angle)*sx/norm
      s=Math.sign(angle)*sy/norm
    }
    theta=Math.sign(angle)*Math.asin(norm/ni)
    q0=ni*Math.cos(theta)
  }
  const front=exterior(ni,orders), back=exterior(ns,orders)
  let tail
  const h=request.longitudinal_harmonics
  if (h!==undefined) {
    check(Number.isInteger(h) && h>H && h<=4 && profiles.length===1 &&
      grid===undefined && nearfield===undefined && rows.every(r=>r.every(e=>e[1]===0)),
      'Use a higher longitudinal cutoff through 4 with one real dielectric layer and Fourier far fields')
    const width=2*h+1
    const all=array(width*width,i=>{
      const m=i%width-h,n=Math.floor(i/width)-h
      return {m,n,K:[sx+m*w/px,sy+n*w/py]}
    })
    const low=[],high=[]
    all.forEach(({m,n},i)=>(Math.max(Math.abs(m),Math.abs(n))<=H?low:high).push(i))
    const magnitudes=high.map(i=>Math.hypot(...all[i].K))
    const maxIndex=Math.sqrt(Math.max(...rows.flat().map(e=>e[0])))
    const ratio=Math.min(...magnitudes)/maxIndex
    check(ratio>1,'Longitudinal tail reaches a material light cone')
    const unit=high.map((i,j)=>all[i].K.map(t=>t/magnitudes[j]))
    tail={all,low,high,unit,h,ratio}
  }
  const load=solve(combine(I,back.Y),combine(I,back.Y,-1))
  // Fold each slab onto the termination below it. The auxiliary
  // forward/backward coordinates do not change across a layer boundary.
  const steps=[]
  if (nearfield!==undefined && layers) {
    const {z_intervals:nz=8,subpixels:p=4}=nearfield??{}
    const cells=profiles.reduce((s,l)=>s+l.rows.length*l.rows[0].length,0)
    check(nz*N**3*profiles.length<=200000 && (nz+1)*p*p*N*cells<=1500000,
      'Reduce stack field quadrature, layers or harmonics')
  }
  const threshold=request.gap_min_amplitude
  if (threshold!==undefined) {
    check(profiles.length===3 && Number.isFinite(threshold) && threshold>=0 && threshold<=1 &&
      profiles[1].rows.length===1 && profiles[1].rows[0].length===1 &&
      profiles[1].rows[0][0][1]===0 && !grid && nearfield===undefined,
      'Gap selection requires three Fourier layers with a transparent uniform middle and no nearfield')
  }
  let rho=load,material
  for (const p of profiles.slice().reverse()) {
    const x=p.dx%px/px,y=p.dy%py/py
    const select=threshold!==undefined && p===profiles[1]
    if (!select) material=(hybrid?hybrid.sites:grid)?staggered(p.rows,orders,dim[0],dim[1],x,y):
      medium(p.rows,orders,H,x,y,dual,tail,p.partition)
    const {r,t,count}=select?
      gapStep(orders,p.rows[0][0][0],2*pi*p.d/w,threshold):propagate(material,2*pi*p.d/w,extra)
    const through=solve(combine(I,product(r,rho),-1),t)
    steps.unshift({through,below:rho,count,medium:nearfield&&layers?material:null})
    rho=combine(r,product(t,product(rho,through)))
  }
  const input=matrix(2*N,2)
  input[central].set([Math.cos(theta)*c,0,-s,0])
  input[central+N].set([Math.cos(theta)*s,0,c,0])
  function entrance(input) {
    const f=solve(combine(product(front.Y,combine(I,rho)),combine(I,rho,-1)),
      product(front.Y,combine(input,input)))
    const reflected=combine(product(combine(I,rho),f),input,-1)
    return {f,reflected}
  }
  // A single evanescent drive carries no normal power. Solve both tangential
  // unit columns at the entrance plane, without incident-flux normalization.
  if (request.incident_K) {
    const {f,reflected}=entrance(input)
    const transmitted=product(combine(I,load),steps.reduce((v,l)=>product(l.through,v),f))
    return {incident_q:front.q[central],tangential_fields:orders.flatMap(({m,n,K},i)=>
      ['R','T'].map(side=>{
        const field=side==='R'?reflected:transmitted
        const q=side==='R'?scale(front.q[i],-1):back.q[i]
        return {side,m,n,K,q,xy_xy:[i,i+N].map(j=>[read(field[j],0),read(field[j],1)])}
      }))}
  }
  function scatter(input) {
    const {f,reflected}=entrance(input)
    let forward=f,net=flux(f,product(rho,f),q0)
    const layer_loss=steps.map(step=>{
      const {through,below}=step
      if (nearfield) step.enter=forward
      forward=product(through,forward)
      const next=flux(forward,product(below,forward),q0)
      const change=net.map((row,i)=>row.map((z,j)=>add(z,scale(next[i][j],-1))))
      net=next
      const a=change[0][0][0],b=change[1][1][0]
      check((a+b)/2-Math.hypot((a-b)/2,...change[0][1])>=-1e-7,'Unresolved layer passivity')
      return change
    })
    const transmitted=product(combine(I,load),forward)
    if(output)output.orders=orders.map(({m,n},i)=>({
      m,n,propagating:back.q[i][0]>0,
      ex:read(transmitted[i],output.column),ey:read(transmitted[i+N],output.column)
    }))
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
    const exterior_fields=request.exterior_fields ? orders.flatMap(({m,n,K},i)=>
      ['R','T'].map(side=>{
        const field=side==='R'?reflected:transmitted
        const q=side==='R'?scale(front.q[i],-1):back.q[i]
        return {side,m,n,K,q,xy_ps:[i,i+N].map(j=>[read(field[j],0),read(field[j],1)])}
      })) : undefined
    return {f,layer_loss,R,T,A,loss,minimum_loss,spectrum,exterior_fields}
  }
  const {f,layer_loss,R,T,A,loss,minimum_loss,spectrum,exterior_fields}=scatter(input)
  const incident={direction:[sx/ni,sy/ni,q0/ni],s_axis:[-s,c,0],
    p_axis:[c*q0/ni,s*q0/ni,-Math.sin(theta)]}
  const local={}
  if (exterior_fields) local.exterior_fields=exterior_fields
  if (tail) local.longitudinal={harmonics:h,added_modes:tail.high.length,
    min_k_over_material_k:tail.ratio,residual:material.residual,
    warnings:['quasistatic_tail_only','compare_full_harmonics']}
  if (request.coherent!==undefined)
    local.coherent=interfere(request.coherent,{scatter,orders,front,ni,q0,c,s})
  if (nearfield!==undefined) {
    const common={orders,px,py,w,extra,size,ni,q0}
    if (!layers) {
      local.nearfield=sample(nearfield,{...common,material,load,rho,f,rows,loss,dx,dy,d})
    } else {
      let z=0
      const fields=profiles.map((p,j)=>{
        const step=steps[j], top_nm=z
        z+=p.d
        check(Number.isFinite(z) && z>top_nm,'Unresolved stack depth')
        const field=sample(nearfield,{...common,...p,material:step.medium,load:step.below,
          rho:j?steps[j-1].below:rho,f:step.enter,loss:layer_loss[j],top_nm})
        return {top_nm,bottom_nm:z,...field}
      })
      local.nearfield=stackFields(fields,loss)
      if (volume?.stack_shape!==undefined) local.nearfield.heat=
        require('./crossedgrid.cjs')(local.nearfield,profiles,px,py,volume)
    }
    if (nearfield?.compare_harmonics!==undefined) {
      const {compare_harmonics:h,volume,...spec}=nearfield
      check(Number.isInteger(h) && h>H && h<=2,'Nearfield comparison supports H=1 to H=2')
      const high=run({...request,harmonics:h,nearfield:spec}).nearfield
      const low=local.nearfield
      if (layers) {
        low.layers.forEach((l,i)=>{l.refinement=compare(l,high.layers[i],h)})
        low.refinement={harmonics:h,flux_A:high.flux_A,operator_A:high.operator_A,
          volume_A:high.volume_A,interfaces:high.interfaces,
          pixel_l1_change:low.layers.reduce((s,l)=>s+l.refinement.pixel_l1_change,0)}
      } else low.refinement=compare(low,high,h)
    }
  }
  const layer_absorption=layer_loss.map(L=>[L[0][0][0],L[1][1][0]])
  const layer_balance_norm=Math.hypot(...loss.flat(2).map((x,i)=>
    x-layer_loss.reduce((s,L)=>s+L.flat(2)[i],0)))
  check(layer_balance_norm<1e-7,'Unresolved layer flux balance')
  const layer_doublings=steps.map(s=>s.count)
  return {...local,...(diagnostic?{probe:diagnostic}:{}),R,T,A,loss,minimum_loss,incident,orders:spectrum,harmonics:H,
    factorization:hybrid?.sites || (grid && !hybrid)?'staggered':dual?'dual_mean':'crossed',
    layer_absorption,layer_loss,layer_balance_norm,layer_doublings,doublings:Math.max(...layer_doublings),
    warnings:['harmonic_refinement_required','loss_from_flux_deficit']}
}

// The normal-component operators depend on the other coordinate's pixel.
// Apply them before the remaining Fourier synthesis, without smearing a
// displacement jump through an additional global transverse projection.
function normalSeries(v,blocks,size,axis) {
  const values=matrix(size)
  const at=(i,j)=>axis===0?i+size*j:j+size*i
  for (let i=0;i<size;i++) for (let j=0;j<size;j++)
    values[i].set(v[at(i,j)],2*j)
  return blocks.map(block=>{
    const result=product(block,values), coeff=[]
    for (let i=0;i<size;i++) for (let j=0;j<size;j++)
      coeff[at(i,j)]=read(result[i],j)
    return coeff
  })
}

function projectLoss(loss,v) {
  return v.reduce((total,[a,b],i)=>{
    const z=add(times(loss[i][0],v[0]),times(loss[i][1],v[1]))
    return total+a*z[0]+b*z[1]
  },0)
}

// Keep both one-sided limits at each interface. The discontinuous
// reconstruction E = D / epsilon can leave a tangential trace error
// even though the truncated tangential Fourier coefficients match.
function stackFields(layers,loss) {
  const {source,incident_cell_W,incident_W_m2,jones}=layers[0]
  const sum=k=>layers.reduce((s,l)=>s+l[k],0)
  const flux_A=projectLoss(loss,jones)
  const interfaces=layers.slice(1).map((l,i)=>{
    const above=layers[i].planes.at(-1), below=l.planes[0]
    const points=above.points.map((p,j)=>{
      const q=below.points[j]
      const gap=key=>Math.hypot(...p[key].slice(0,2).flat().map((x,k)=>x-q[key][k>>1][k%2]))
      return {tangential_E_gap_V_m:gap('E_V_m'),tangential_H_gap_A_m:gap('H_A_m')}
    })
    return {z_nm:l.top_nm,points}
  })
  const volume_A=sum('volume_A'), operator_A=sum('operator_A')
  const l1=k=>layers.reduce((s,l)=>s+Math.abs(l[k]),0)
  return {source,incident_cell_W,incident_W_m2,jones,layers,interfaces,flux_A,operator_A,volume_A,
    flux_error:sum('flux_A')-flux_A,volume_error:volume_A-flux_A,operator_error:operator_A-flux_A,
    volume_error_l1:l1('volume_error'),operator_error_l1:l1('operator_error'),
    xy_change_l1:l1('xy_change'),z_change_l1:l1('z_change')}
}

function sample(spec,{material:M,load,rho,f,orders,rows,loss,px,py,dx,dy,w,d,extra,size,ni,q0,top_nm=0}) {
  const {source,incident_W_m2:irr,jones=[1,0],probes=[],subpixels:p=4,z_intervals:nz=8}=spec??{}
  const N=orders.length, nx=rows[0].length, ny=rows.length
  const Z0=376.730313668, E0=Math.sqrt(2*irr*Z0/ni), k0=2*pi/w
  check(typeof source==='string' && source.trim() && Number.isFinite(irr) && irr>0 &&
    Number.isFinite(E0) && Array.isArray(jones) && jones.length===2,'Require source, incident_W_m2 and Jones pair')
  const v=jones.map(z=>Number.isFinite(z)?[z,0]:z)
  check(v.every(z=>Array.isArray(z) && z.length===2 && z.every(Number.isFinite)) &&
    Math.abs(abs2(v[0])+abs2(v[1])-1)<1e-12,'Require unit incident p,s Jones vector')
  check(Number.isInteger(p) && p>=2 && p<=32 && p%2===0 &&
    Number.isInteger(nz) && nz>=4 && nz<=64 && nz%4===0 &&
    Array.isArray(probes) && probes.length<=32 && (nz+1)*nx*ny*p*p*N<=1500000 &&
    nz*N**3<=200000,'Invalid or excessive nearfield quadrature')
  const partition=spec.partition===undefined?null:
    preparePartition(spec.partition,{rows,orders,nx,ny,px,py,dx,dy,p,nz})
  const volume=spec.volume
  const cols=nx*p,lines=ny*p
  let mapped,moment=0
  if(volume!==undefined) {
    check(volume&&Array.isArray(volume.origin_m)&&volume.origin_m.length===3&&
      volume.origin_m.every(Number.isFinite)&&Number.isFinite(volume.atol)&&volume.atol>=0,
      'Specify optical origin_m and absolute loss tolerance')
    mapped=Array(cols*lines*(nz/2)).fill(0)
  }
  const drive=v.map(z=>Float64Array.from(z))
  const flux_A=projectLoss(loss,v)
  const I=eye(2*N), S=propagate(M,k0*d/nz,extra)
  const term=[], through=[]
  term[nz]=load
  for (let j=nz-1;j>=0;j--) {
    through[j]=solve(combine(I,product(S.r,term[j+1]),-1),S.t)
    term[j]=combine(S.r,product(S.t,product(term[j+1],through[j])))
  }
  const load_error=norm(combine(term[0],rho,-1))

  function coordinate(u,count,side) {
    check(Number.isFinite(u) && Math.abs(u)<1e6 && [undefined,'-','+'].includes(side),
      'Use finite x_nm,y_nm and optional side signs')
    const t=(u+0.5)*count
    const edge=count>1 && Math.abs(t-Math.round(t))<1e-9
    const i=edge?Math.round(t)-(side==='-'?1:0):Math.floor(t)
    return {edge,i:((i%count)+count)%count}
  }
  const points=probes.map(({x_nm:x,y_nm:y,x_side,y_side})=>{
    check(Number.isFinite(x) && Number.isFinite(y),'Require probe coordinates')
    const a=coordinate((x-dx)/px,nx,x_side), b=coordinate((y-dy)/py,ny,y_side)
    check(!(a.edge && b.edge),'Avoid pixel corners')
    check((!a.edge || x_side) && (!b.edge || y_side),'Specify side at pixel edges')
    const xCell=((x-dx)/px+0.5)*nx, yCell=((y-dy)/py+0.5)*ny
    const corner_nm=Math.hypot((xCell-Math.round(xCell))*px/nx,(yCell-Math.round(yCell))*py/ny)
    return {x,y,i:a.i,j:b.i,corner_nm}
  })
  let forward=product(f,drive)
  const pixel_A=rows.map(row=>row.map(()=>0))
  const planes=[]
  const values=array(nz+1,z=>{
    if (z) forward=product(through[z-1],forward)
    const backward=product(term[z],forward)
    const E=combine(forward,backward), g=combine(forward,backward,-1)
    const Ex=E.slice(0,N), Ey=E.slice(N)
    const Dz=orders.map(({K:[x,y]},i)=>scale(add(scale(g[i],x),scale(g[i+N],y)),-1))
    const Ez=product(M.inverse,Dz)
    const Hz=orders.map(({K:[x,y]},i)=>add(scale(Ey[i],x),scale(Ex[i],-y)))
    const Dx=normalSeries(Ex,M.xBlocks,size,0), Dy=normalSeries(Ey,M.yBlocks,size,1)
    if (partition) partition.integrate(Dx,Dy,Ez,weight(z,1),z%2?0:weight(z,2))
    function point(x,y,i,j,full) {
      const e=rows[j][i]
      const wave=orders.map(({K})=>{
        const a=k0*(K[0]*x+K[1]*y)
        check(Math.abs(a)<1e8,'Unresolved transverse phase')
        return [Math.cos(a),Math.sin(a)]
      })
      const series=u=>u.reduce((s,q,k)=>add(s,times(q,wave[k])),[0,0])
      const field=[times(series(Dx[j]),inv(e)),times(series(Dy[i]),inv(e)),series(Ez)]
      const density=e[1]*field.reduce((s,t)=>s+abs2(t),0)
      if (!full) return density
      const E_V_m=field.map(v=>scale(v,E0))
      const H_A_m=[scale(series(g.slice(N)),-1),series(g.slice(0,N)),series(Hz)].map(v=>scale(v,E0/Z0))
      const generation_W_m3=density*irr*k0*1e9/ni
      check([...E_V_m.flat(),...H_A_m.flat(),generation_W_m3].every(Number.isFinite),'Invalid field')
      return {pixel_xy:[i,j],E_V_m,H_A_m,generation_W_m3}
    }
    planes.push({z_nm:top_nm+z*d/nz,points:points.map(({x,y,i,j})=>point(x,y,i,j,true))})
    // Independent constitutive quadratic form uses the full operator
    // rather than the sampled wall reconstruction or outgoing powers.
    function dissipate(F,C) {
      const D=product(C,F)
      return F.reduce((s,[x,y],i)=>s+x*D[i][1]-y*D[i][0],0)
    }
    const spectral=dissipate(Ex,M.X)+dissipate(Ey,M.Y)+dissipate(Ez,M.Z)
    function lateral(count) {
      let sum=0
      for (let j=0;j<ny;j++) for (let i=0;i<nx;i++) {
        if (rows[j][i][1]===0) continue
        let value=0
        for (let b=0;b<count;b++) for (let a=0;a<count;a++) {
          const x=dx+px*((i+(a+0.5)/count)/nx-0.5)
          const y=dy+py*((j+(b+0.5)/count)/ny-0.5)
          const q=point(x,y,i,j,false)
          value+=q
          if (partition && count===p) partition.deposit(i*p+a,j*p+b,q*weight(z,1)/(cols*lines))
          if(mapped&&count===p) {
            const k=(j*p+b)*cols+i*p+a
            const v=q*weight(z,1)/(cols*lines)
            moment+=v*z*d/nz
            // Shared even nodes contribute half to each Simpson panel pair.
            if(z===0||z===nz||z%2) mapped[Math.min(nz/2-1,Math.floor(z/2))*cols*lines+k]+=v
            else {
              mapped[(z/2-1)*cols*lines+k]+=v/2
              mapped[z/2*cols*lines+k]+=v/2
            }
          }
        }
        value/=nx*ny*count*count
        if (count===p) pixel_A[j][i]+=value*weight(z,1)
        sum+=value
      }
      return sum
    }
    return [lateral(p),lateral(p/2),spectral]
  })
  function weight(z,stride) {
    return k0*d*stride*(z===0 || z===nz?1:(z/stride)%2?4:2)/(3*nz*q0)
  }
  const integrate=(i,stride)=>values.reduce((s,row,j)=>s+(j%stride?0:row[i]*weight(j,stride)),0)
  const volume_A=integrate(0,1), operator_A=integrate(2,1)
  const xy_change=volume_A-integrate(1,1), z_change=volume_A-integrate(0,2)
  const incident_cell_W=irr*q0/ni*px*py*1e-18
  check([volume_A,operator_A,xy_change,z_change,load_error,incident_cell_W].every(Number.isFinite) &&
    incident_cell_W>0,'Unresolved absorption audit')
  let heat
  if(mapped) {
    const spacing_m=[px/cols,py/lines,2*d/nz].map(x=>x*1e-9)
    const cell=spacing_m.reduce((a,b)=>a*b)
    const origin_m=[dx-px/2,dy-py/2,top_nm].map((v,i)=>volume.origin_m[i]+v*1e-9)
    const total_W=volume_A*incident_cell_W
    const power=mapped.map(v=>v*incident_cell_W)
    const mapping_error_W=power.reduce((a,b)=>a+b,0)-total_W
    const generation_W_m3=power.map(w=>w/cell)
    const mappedMoment=mapped.reduce((s,v,i)=>s+v*(2*Math.floor(i/(cols*lines))+1)*d/nz,0)
    const shift_z_m=volume_A?(mappedMoment-moment)*1e-9/volume_A:null
    const centroid_z_m=volume_A?origin_m[2]+moment*1e-9/volume_A:null
    check(Math.abs(mapping_error_W)<=1e-10*incident_cell_W&&
      origin_m.every((x,i)=>Number.isFinite(x)&&x+spacing_m[i]>x)&&
      generation_W_m3.every(v=>Number.isFinite(v)&&v>=0),'Invalid heat map')
    const error=Math.max(...[volume_A-flux_A,operator_A-flux_A,xy_change,z_change].map(Math.abs))
    const pass=error<=volume.atol
    heat={source,total_W,mapping_error_W,centroid_z_m,shift_z_m,error,atol:volume.atol,
      status:pass?'mapped':'loss_unresolved',grid:pass?{frame:'bench',origin_m,spacing_m,
        shape:[cols,lines,nz/2],generation_W_m3}:null}
  }
  const areas=partition?{partition:partition.report(incident_cell_W,operator_A,volume_A)}:{}
  return {...areas,...(mapped?{heat}:{}),source,incident_W_m2:irr,incident_cell_W,incident_E_V_m:E0,jones:v,
    probes,nearest_grid_corner_nm:points.map(q=>q.corner_nm),planes,subpixels:p,z_intervals:nz,pixel_A,pixel_W:pixel_A.map(row=>row.map(a=>a*incident_cell_W)),
    volume_A,operator_A,flux_A,xy_change,z_change,volume_error:volume_A-flux_A,
    operator_error:operator_A-flux_A,load_error}
}

function compare(low,high,harmonics) {
  const distance=(a,b)=>Math.hypot(...a.flat().map((x,i)=>x-b[i>>1][i%2]))
  const change=high.planes.map((plane,z)=>plane.points.map((p,i)=>{
    const q=low.planes[z].points[i]
    return {E_change_V_m:distance(p.E_V_m,q.E_V_m),H_change_A_m:distance(p.H_A_m,q.H_A_m),
      generation_change_W_m3:p.generation_W_m3-q.generation_W_m3}
  }))
  const pixel_change=high.pixel_A.map((row,j)=>row.map((a,i)=>a-low.pixel_A[j][i]))
  const area=low.partition ? {partition:{
    ...high.partition,harmonic_change:difference(high.partition.A,low.partition.A)}} : {}
  return {...area,harmonics,volume_A:high.volume_A,operator_A:high.operator_A,flux_A:high.flux_A,
    xy_change:high.xy_change,z_change:high.z_change,pixel_change,
    pixel_l1_change:pixel_change.flat().reduce((s,x)=>s+Math.abs(x),0),change}
}

// A Cartesian partition covers one full period from any phase origin.
// Split each bin at material walls. Also retain the fractional coverage
// of every piecewise-constant midpoint cell for the heat-map comparison.
function splitAxis(edges,period,shift,count,p) {
  check(Array.isArray(edges) && edges.length>=2 && edges.length<=65 &&
    edges.every((x,i)=>Number.isFinite(x) && Math.abs(x/period)<=100 &&
      (!i || (x-edges[i-1])/period>1e-10)) &&
    Math.abs((edges.at(-1)-edges[0])/period-1)<1e-12,
    'Partition edges must increase and span exactly one period')
  const pieces=[], overlaps=array(count*p,()=>[])
  for (let b=0;b<edges.length-1;b++) {
    const left=edges[b]/period, right=edges[b+1]/period
    const origin=shift/period-0.5
    const first=Math.floor((left-origin)*count)
    const last=Math.ceil((right-origin)*count)
    for (let k=first;k<last;k++) {
      const start=origin+k/count
      const lo=Math.max(left,start), hi=Math.min(right,origin+(k+1)/count)
      if (hi<=lo) continue
      const index=((k%count)+count)%count
      pieces.push({index,bin:b,width:hi-lo,mid:(lo+hi)/2})
      for (let i=0;i<p;i++) {
        const a=start+i/(p*count), c=start+(i+1)/(p*count)
        const weight=(Math.min(hi,c)-Math.max(lo,a))*p*count
        if (weight>0) overlaps[index*p+i].push({bin:b,weight})
      }
    }
  }
  return {pieces,overlaps}
}

function difference(a,b) {
  const delta=a.map((row,j)=>row.map((v,i)=>v-b[j][i]))
  const abs=delta.flat().map(Math.abs)
  return {delta,l1:abs.reduce((s,v)=>s+v,0),max:Math.max(...abs)}
}

// Integral of exp(i 2 pi m x) over a fractional period interval.
function moment(m,{width,mid}) {
  if (!m) return [width,0]
  if (width===1) return [0,0]
  const phase=2*pi*m*mid
  return scale([Math.cos(phase),Math.sin(phase)],Math.sin(pi*m*width)/(pi*m))
}

function preparePartition(spec,{rows,orders,nx,ny,px,py,dx,dy,p,nz}) {
  const {x_nm,y_nm}=spec??{}
  const X=splitAxis(x_nm,px,dx,nx,p), Y=splitAxis(y_nm,py,dy,ny,p)
  const cells=X.pieces.length*Y.pieces.length, N=orders.length
  check(cells*(nz+1)*N*N<=4000000,'Reduce partition, depth or Fourier budget')
  const blank=()=>array(y_nm.length-1,()=>array(x_nm.length-1,()=>0))
  const A=blank(), coarse=blank(), sampled_A=blank(), parts=[]
  for (const x of X.pieces) for (const y of Y.pieces) {
    const e=rows[y.index][x.index]
    if (!e[1]) continue
    // The carrier cancels in |E|². Include both signs of every beat.
    const G=orders.map((a,i)=>orders.slice(0,i+1).map((b,j)=>
      scale(times(moment(a.m-b.m,x),moment(a.n-b.n,y)),i===j?1:2)))
    parts.push({x,y,G,im:e[1],denom:abs2(e)})
  }
  function integrate(Dx,Dy,Ez,fineWeight,coarseWeight) {
    for (const {x,y,G,im,denom} of parts) {
      const u=Dx[y.index], v=Dy[x.index]
      let value=0
      for (let i=0;i<N;i++) for (let j=0;j<=i;j++) {
        const [c,s]=G[i][j]
        // Re(E_i conj(E_j) G_ij) for each field component.
        function pair(F) {
          const a=F[i], b=F[j]
          return c*(a[0]*b[0]+a[1]*b[1])+s*(a[0]*b[1]-a[1]*b[0])
        }
        value+=im*((pair(u)+pair(v))/denom+pair(Ez))
      }
      A[y.bin][x.bin]+=fineWeight*value
      coarse[y.bin][x.bin]+=coarseWeight*value
    }
  }
  function deposit(i,j,value) {
    for (const x of X.overlaps[i]) for (const y of Y.overlaps[j])
      sampled_A[y.bin][x.bin]+=value*x.weight*y.weight
  }
  function report(incident_W,operator_A,volume_A) {
    const sum=grid=>grid.flat().reduce((s,v)=>s+v,0)
    const operator_error=sum(A)-operator_A, sample_error=sum(sampled_A)-volume_A
    const power_W=A.map(row=>row.map(v=>v*incident_W))
    check([operator_error,sample_error,...power_W.flat(),...coarse.flat()].every(Number.isFinite) &&
      Math.min(...A.flat())>=-1e-11,'Unresolved partition integral')
    return {x_nm,y_nm,A,power_W,sampled_A,xy_error:difference(sampled_A,A),
      z_change:difference(A,coarse),operator_error,sample_error}
  }
  return {integrate,deposit,report}
}

// The two incident columns now represent distinct Bloch orders with
// specified polarizations. Both are normalized to the same axial flux.
function interfere(spec,{scatter,orders,front,ni,q0,c,s}) {
  const {source,inputs}=spec??{}
  check(typeof source==='string' && source.trim() && Array.isArray(inputs) &&
    inputs.length===2 && inputs.every(Boolean),'Use two coherent front inputs with provenance')
  const complex=z=>Array.isArray(z) && z.length===2 && z.every(Number.isFinite)
  const N=orders.length, drive=matrix(2*N,2)
  const ports=inputs.map(({m,n,jones,amplitude_sqrt_W:a},j)=>{
    const i=orders.findIndex(o=>o.m===m && o.n===n)
    check(i>=0 && front.q[i][0]>0 && complex(a) && abs2(a)>0 &&
      Array.isArray(jones) && jones.length===2 && jones.every(complex) &&
      Math.abs(abs2(jones[0])+abs2(jones[1])-1)<1e-12,'Require propagating order and unit Jones pair')
    const [x,y]=orders[i].K, k=Math.hypot(x,y), q=front.q[i][0]
    const sign=x*c+y*s<0?-1:1
    const cx=k===0?c:sign*x/k, cy=k===0?s:sign*y/k
    const p_axis=[cx*q/ni,cy*q/ni,-(cx*x+cy*y)/ni],s_axis=[-cy,cx,0]
    for (let u=0;u<2;u++) {
      const e=add(scale(jones[0],p_axis[u]),scale(jones[1],s_axis[u]))
      drive[i+u*N].set(scale(e,Math.sqrt(q0/q)),2*j)
    }
    return {m,n,jones,amplitude_sqrt_W:a,power_W:abs2(a),direction:[x/ni,y/ni,q/ni],p_axis,s_axis}
  })
  check(ports[0].m!==ports[1].m || ports[0].n!==ports[1].n,'Specify distinct orders')
  const incident_W=ports[0].power_W+ports[1].power_W
  check(Number.isFinite(incident_W),'Unresolved coherent power')
  const {spectrum,layer_loss,loss,minimum_loss}=scatter(drive)
  const amplitudes=ports.map(p=>p.amplitude_sqrt_W)
  const outgoing={R:0,T:0}
  const outputs=spectrum.map(({m,n,side,direction,p_axis,s_axis,jones})=>{
    let incoherent_W=0,overlap=[0,0]
    const field_sqrt_W=jones.map(row=>{
      const [a,b]=row.map((z,i)=>times(z,amplitudes[i]))
      incoherent_W+=abs2(a)+abs2(b)
      overlap=add(overlap,times([a[0],-a[1]],b))
      return add(a,b)
    })
    const power_W=abs2(field_sqrt_W[0])+abs2(field_sqrt_W[1])
    outgoing[side]+=power_W
    const swing=2*Math.hypot(...overlap)
    return {m,n,side,direction,p_axis,s_axis,columns:jones,field_sqrt_W,power_W,
      incoherent_W,interference_W:power_W-incoherent_W,
      phase_range_W:[incoherent_W-swing,incoherent_W+swing]}
  })
  const layer_W=layer_loss.map(L=>projectLoss(L,amplitudes))
  const absorbed_W=layer_W.reduce((s,v)=>s+v,0)
  const balance_W=incident_W-outgoing.R-outgoing.T-absorbed_W
  check(Math.abs(balance_W)<=1e-7*incident_W,'Unresolved coherent flux')
  return {source,inputs:ports,orders:outputs,incident_W,reflected_W:outgoing.R,
    transmitted_W:outgoing.T,absorbed_W,balance_W,layer_W,layer_loss,loss,minimum_loss}
}

// Uniform middle layer in the same auxiliary ports as propagate().
// Retain a decaying mode as a field connection, never as a unit power
// channel. For a suppressed connection both faces see the outgoing load.
function gapStep(orders,eps,depth,threshold) {
  const N=orders.length,r=matrix(2*N),t=matrix(2*N)
  const one=[1,0]
  const sub=(a,b)=>add(a,scale(b,-1))
  orders.forEach(({K:[x,y]},i)=>{
    const k=Math.hypot(x,y),z=eps-x*x-y*y
    check(Math.abs(z)>1e-12,'Grazing gap mode')
    const q=Math.sqrt(Math.abs(z)),arg=q*depth
    check(arg<1e8,'Unresolved gap phase')
    const decay=Math.exp(-arg)
    const phase=z>0?[Math.cos(arg),Math.sin(arg)]:
      [threshold===1 || decay<threshold*(1-1e-12)?0:decay,0]
    const root=z>0?[q,0]:[0,q]
    const p=k?[x/k,y/k]:[1,0],s=[-p[1],p[0]]
    for (const [axis,Y] of [[p,scale(inv(root),eps)],[s,root]]) {
      const R=times(sub(one,Y),inv(add(one,Y)))
      const R2=times(R,R), P2=times(phase,phase)
      const denom=sub(one,times(R2,P2))
      check(abs2(denom)>1e-26,'Ill-conditioned auxiliary gap')
      const rr=times(times(R,sub(one,P2)),inv(denom))
      const tt=times(times(phase,sub(one,R2)),inv(denom))
      for (let a=0;a<2;a++) for (let b=0;b<2;b++) {
        const weight=axis[a]*axis[b]
        for (let j=0;j<2;j++) {
          r[i+a*N][2*(i+b*N)+j]+=weight*rr[j]
          t[i+a*N][2*(i+b*N)+j]+=weight*tt[j]
        }
      }
    }
  })
  return {r,t,count:0}
}

// Exit tangential spectrum in the incident electric amplitude convention.
// Called only for the central input of a normal, continuous-space run.
module.exports.exitSpectrum=function(request,column){
  check((request.angle_deg??0)===0&&(request.azimuth_deg??0)===0&&
    request.coherent===undefined&&(column===0||column===1),"Use a single Cartesian incidence")
  const output={column},result=run(request,undefined,undefined,output)
  return {orders:output.orders,T:result.T[column]}
}

// Single symmetric slab. Recenter the pixel mirrors before restricting
// to the two invariant subspaces excited by the normal-incidence ports.
function mirrorSlab(base,h,fe) {
  const {wavelength_nm:w,period_nm:px,period_y_nm:py=px,thickness_nm:d,
    incident_n:index=1,substrate_n:ns=1,angle_deg:angle=0,azimuth_deg:phi=0}=base
  check(Number.isInteger(h) && (fe || (h>=(base.harmonics??1) && h<=5)) &&
    !angle && !phi && index===ns && !base.layers && base.longitudinal_harmonics===undefined &&
    base.factorization!=='dual_mean','Use normal incidence at zero azimuth, equal ports, a single flat crossed profile and, for Fourier control, H <= mirror_harmonics <= 5')
  const rows=base.indices.map(row=>row.map(permittivity))
  check(rows.every(row=>row.every(z=>z[1]===0)),'Mirror control requires a lossless slab')
  function center(lines) {
    const n=lines[0].length
    for (let k=0;k<n;k++)
      if (lines.every(row=>row.every((z,i)=>z[0]===row[(k-i+n)%n][0])))
        return 0.5-(k+1)/(2*n)
    throw new RangeError('Need both pixel mirrors')
  }
  const dx=center(rows),dy=center(rows[0].map((_,i)=>rows.map(row=>row[i])))
  const size=fe?fe.size:2*h+1,N=size**2
  const mass=m=>1-(fe?.consistent??0)*2/3*Math.sin(pi*m/size)**2
  // Hybrid control: retain the normalized edge material integrals but
  // remove homogeneous dispersion along the selected axes in both curls
  // and both exterior loads. Keep the signed staggered Nyquist mode.
  const wave=(m,p,axis)=>!fe || fe.spectral_curl?.includes(axis)?
    m*w/p:w/p*size/pi*Math.sin(pi*m/size)/Math.sqrt(mass(m))
  const orders=array(N,i=>{
    const m=i%size-h,n=Math.floor(i/size)-h
    return {m,n,K:[wave(m,px,'x'),wave(n,py,'y')]}
  })
  if (fe) {
    check(size%rows.length===0 && size%rows[0].length===0,'Align element boundaries to the pixels')
    check(orders.every(({K,m,n})=>{
      const limit=index*index,exact=(m*w/px)**2+(n*w/py)**2
      return (K[0]**2+K[1]**2-limit)*(exact-limit)>0 &&
        (exact>limit || (m!==-h && n!==-h))
    }) && w*h/Math.max(px,py)>index,'Element and continuum open channels differ')
  }
  const full=fe?edgeMedium(rows,orders,dx,dy,size,fe.consistent,mass):medium(rows,orders,h,dx,dy,false)
  const load=exterior(index,orders).Y
  const channels=array(2,j=>{
    // Driven component even in both coordinates, other component odd in both.
    const basis=[]
    for (let odd=0;odd<=1;odd++) for (let a=odd;a<=h;a++) for (let b=odd;b<=h;b++) {
      const col=[]
      // At Nyquist only a single mode exists. Its reflection sign
      // depends on the position of the edge relative to the mirror.
      const modes=(k,axis,shift)=>{
        if (fe && k===h) {
          const offset=Math.round(2*size*shift)+((j^odd)===axis?1:0)
          return Math.abs(offset)%2===odd?[-h]:[]
        }
        return k?[k,-k]:[0]
      }
      const x=modes(a,0,dx),y=modes(b,1,dy)
      if (!x.length || !y.length) continue
      const weight=1/Math.sqrt(x.length*y.length)
      for (const m of x) for (const n of y)
        col.push([(j^odd)*N+(n+h)*size+m+h,odd?Math.sign(m*n)*weight:weight])
      basis.push(col)
    }
    const count=basis.length
    function restrict(M) {
      const out=matrix(count)
      basis.forEach((col,i)=>basis.forEach((row,k)=>{
        for (const [p,x] of col) for (const [q,y] of row) {
          out[i][2*k]+=x*y*M[p][2*q]
          out[i][2*k+1]+=x*y*M[p][2*q+1]
        }
      }))
      return out
    }
    const A=restrict(full.A),B=restrict(full.B),Y=restrict(load)
    // At the midplane start either E or g at I, the other at zero.
    // Alternate the Maxwell blocks in a direct half-depth Taylor series.
    function advance(X,Z) {
      let even=eye(count),odd=matrix(count),term=even,previous=Infinity
      for (let k=1;k<=64;k++) {
        term=product(k%2?X:Z,term)
        const f=pi*d/(w*k)
        for (const row of term) for (let i=0;i<row.length;i+=2) {
          const t=row[i]
          row[i]=-f*row[i+1]
          row[i+1]=f*t
        }
        if (k%2) odd=combine(odd,term)
        else even=combine(even,term)
        const magnitude=norm(term)
        check(magnitude<1e6,'Excessive mirror series growth')
        if (k>2 && Math.max(previous,magnitude)<2e-14) return {even,odd,k}
        previous=magnitude
      }
      throw new RangeError('Unresolved mirror series')
    }
    const {even:C,odd:D,k:k1}=advance(B,A),{even:G,odd:F,k:k2}=advance(A,B)
    // Y E + g = 2Y u at entry, Y E - g = 0 at exit.
    const u=matrix(count,1)
    u[0][0]=1
    const rhs=product(Y,u)
    let residual=0
    function match(M) {
      const x=solve(M,rhs)
      residual=Math.max(residual,norm(combine(product(M,x),rhs,-1))/index)
      check(residual<1e-9,'Unresolved mirror port match')
      return x
    }
    const even=product(C,match(combine(product(Y,C),D,-1)))
    const odd=product(F,match(combine(G,product(Y,F),-1)))
    const t=combine(even,odd),r=combine(combine(even,odd,-1),u,-1)
    const power=v=>product(Y,v).reduce((z,[x,y],i)=>z+x*v[i][0]+y*v[i][1],0)/index
    const R=power(r),T=power(t),T0=abs2(t[0])
    check(Math.abs(R+T-1)<1e-8 && T0<=T+1e-8,'Mirror flux mismatch')
    return {block_size:count,polarization:j?'s':'p',r:scale(read(r[0],0),j?1:-1),t:read(t[0],0),
      R,T,T0,port_residual:residual,terms:Math.max(k1,k2)}
  })
  return {...(fe?{elements:fe}:{harmonics:h}),block_size:channels[0].block_size,reference_planes_nm:[0,d],channels,
    T0_unpolarized:(channels[0].T0+channels[1].T0)/2}
}

// Periodic lowest-order rectangular edge elements in a mass-normalized
// discrete Fourier basis. Along an edge its shape is constant. In the
// other coordinate it is linear, as is Ez along both coordinates.
function edgeMedium(rows,orders,dx,dy,size,consistent,mass) {
  const cache=new Map()
  function cells(u,v) {
    const key=u+','+v
    if (!cache.has(key)) {
      let value=[0,0]
      for (let y=0;y<size;y++) for (let x=0;x<size;x++) {
        const phi=-2*pi*(u*((x+.5)/size-.5+dx)+v*((y+.5)/size-.5+dy))
        const eps=rows[Math.floor(y*rows.length/size)][Math.floor(x*rows[0].length/size)][0]
        value=add(value,scale([Math.cos(phi),Math.sin(phi)],eps/(size*size)))
      }
      cache.set(key,value)
    }
    return cache.get(key)
  }
  // On [-1,1], a normalized linear Bloch interpolant is proportional
  // to cos(theta) + i u sin(theta). The mean u² is 1/3, or 1 lumped.
  function hat(a,b) {
    const x=pi*a/size,y=pi*b/size
    return (Math.cos(x)*Math.cos(y)+(1-2*consistent/3)*Math.sin(x)*Math.sin(y))/
      Math.sqrt(mass(a)*mass(b))
  }
  const N=orders.length,X=matrix(N),Y=matrix(N),Z=matrix(N)
  orders.forEach(({m,n},i)=>orders.forEach(({m:a,n:b},j)=>{
    const e=cells(m-a,n-b),x=hat(m,a),y=hat(n,b)
    X[i].set(scale(e,y),2*j)
    Y[i].set(scale(e,x),2*j)
    Z[i].set(scale(e,x*y),2*j)
  }))
  return operators(orders,X,Y,solve(Z,eye(N)))
}
