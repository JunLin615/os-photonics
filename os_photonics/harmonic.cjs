'use strict'

// Frequency-domain control for the 2D Yee stencil. This is the exact
// outgoing lattice problem at one frequency, without a finite pulse.
const reduce = require('./block.cjs')
const pi = Math.PI, Z0 = 376.730313668
const array = (n,f)=>Array.from({length:n},(_,i)=>f(i))
const add = ([a,b],[c,d])=>[a+c,b+d]
const sub = ([a,b],[c,d])=>[a-c,b-d]
const mul = ([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const scale = ([a,b],f)=>[a*f,b*f]
const abs2 = ([a,b])=>a*a+b*b
const phase = x=>[Math.cos(x),Math.sin(x)]
const zero=[0,0], one=[1,0]

// Public single-grid entry. yee2d and strips also call the kernel with
// explicit spacing and Courant number after validating their own grids.
module.exports = function harmonic(model,h,S) {
  if (h!==undefined) return solve(model,h,S)
  const {wavelength_nm:w,period_nm:P,thickness_nm:d,spacing_nm:dx,courant:c=0,
    angle_deg:a=0,incident_n:n=1,substrate_n:ns=1,layers,polarization,absorption}=model
  if (![w,P,dx].every(x=>Number.isFinite(x) && x>0) ||
      !Number.isFinite(c) || c<0 || c>Math.SQRT1_2 || n!==1 || ns!==1 ||
      !Number.isFinite(a) || Math.abs(a)>=90 || !['s','p'].includes(polarization))
    throw new RangeError('Require positive lengths, vacuum ports, s/p, valid angle, fill and Courant number')
  const integer=x=>Number.isSafeInteger(Math.round(x)) && Math.abs(x-Math.round(x))<1e-9
  const N=Math.round(P/dx)
  if (!integer(P/dx) || N<4 || N>96) throw new RangeError('Align period to 4..96 cells')
  if (layers!==undefined && (!Array.isArray(layers) || !layers.length ||
      [d,model.fill,model.shift_nm,model.ridge,model.groove].some(v=>v!==undefined)))
    throw new RangeError('Choose either layers or one flat profile')
  function material({n,sigma_S_m=0}={}) {
    if (!Number.isFinite(n) || n<1 || !Number.isFinite(sigma_S_m) || sigma_S_m<0)
      throw new RangeError('Require dielectric n>=1 and nonnegative conductivity')
    const im=Z0*sigma_S_m*w*1e-9/(2*pi)
    const r=Math.sqrt((n*n+Math.hypot(n*n,im))/2)
    const index=[r,im/(2*r)]
    if (!(w>=8*dx*Math.hypot(...index))) throw new RangeError('Resolve shortest wavelength')
    return {n,sigma_S_m,index}
  }
  let depth=0
  const profiles=(layers??[model]).map(({thickness_nm:t,fill,shift_nm=0,ridge,groove})=>{
    const B=Math.round(fill*N)
    if (!Number.isFinite(t) || !integer(t/dx) || Math.round(t/dx)<1 ||
        !Number.isFinite(shift_nm) || !Number.isFinite(fill) || fill<0 || fill>1 ||
        !integer(fill*N) || (B>0 && B<N && !integer((N-B)/2+shift_nm/dx)))
      throw new RangeError('Align depth and ridge edges to the grid')
    depth+=Math.round(t/dx)
    if ((depth+2)*N**3>8e6) throw new RangeError('Harmonic strip block budget exceeded')
    return {thickness_nm:t,fill,shift_nm,ridge:material(ridge),groove:material(groove)}
  })
  const stack=profiles.map(({thickness_nm,fill,shift_nm,ridge,groove})=>
    ({thickness_nm,fill,shift_nm,ridge_n:ridge.index,groove_n:groove.index}))
  const equivalent_device={wavelength_nm:w,period_nm:P,angle_deg:a,
    ...(layers===undefined ? stack[0] : {layers:stack})}
  const solver={wavelength_nm:w,period_nm:P,thickness_nm:depth*dx,polarization,
    angle_deg:a,profiles,absorption}
  return {polarization,spacing_nm:dx,courant:c,equivalent_device,...solve(solver,dx,c)}
}

function solve(model,h,S) {
  const {wavelength_nm:w,period_nm:P,thickness_nm:d,profiles=[model],absorption,
    polarization,angle_deg=0}=model
  const N=Math.round(P/h), D=Math.round(d/h)
  if (N>96 || (D+2)*N**3>8e6) throw new RangeError('Harmonic strip block budget exceeded')
  const tm=polarization==='p', om=pi*S*h/w
  const k=S===0 ? 2*pi*h/w : 2*Math.sin(om)/S
  // Solve for the periodic envelope of U = exp(i beta x) * envelope.
  // Gauge both transverse links, including the seam and TM loss edges.
  const s=Math.sin(pi*angle_deg/180), q0=Math.sqrt(1-s*s)
  const beta=2*pi*h*s/w
  const plus=phase(beta), minus=phase(-beta)
  const media=[array(N,()=>one)], layer=[]
  for (const [l,{fill=0,shift_nm,ridge,groove,thickness_nm,at}] of profiles.entries()) {
    const width=Math.round(fill*N), start=width===N || !width ? 0 : Math.round((N-width)/2+shift_nm/h)
    const row=array(N,x=>{
      const m=at ? at(x,N) : ((x-start)%N+N)%N<width ? ridge : groove
      return [m.n*m.n,Z0*m.sigma_S_m*h*1e-9*Math.cos(om)/k,m.sigma_S_m]
    })
    for (let z=0;z<Math.round(thickness_nm/h);z++) {
      media.push(row)
      layer.push(l)
    }
  }
  const eps=z=>media[z]??media[0]
  function face(a,b) {
    if (!tm) return one
    const [r,i]=add(a,b)
    return scale([r,-i],2/(r*r+i*i))
  }
  const modes=array(N,j=>{
    const m=j-Math.floor(N/2)
    const kx=s+m*w/P
    const b=k*k/4-Math.sin(beta/2+pi*m/N)**2
    const a=1-kx*kx
    if (Math.abs(a)<1e-12 || Math.abs(b)<1e-12 || (a>0)!==(b>0)) throw new RangeError('Unresolved cutoff')
    const kz=b>0 ? 2*Math.asin(Math.sqrt(b)) : null
    const step=b>0 ? phase(kz) : [Math.exp(-2*Math.asinh(Math.sqrt(-b))),0]
    return {m,kx,kz,step,q:Math.sqrt(Math.max(a,0))}
  })
  // Maps a vacuum trace to its adjacent outward ghost plane. All
  // evanescent harmonics use the decaying root of the lattice dispersion.
  const kernel=array(N,j=>scale(modes.reduce((s,{m,step})=>
    add(s,mul(step,phase(2*pi*m*j/N))),zero),1/N))
  const normal=modes[Math.floor(N/2)].kz
  const incident=phase(-normal/2)
  const drive=mul([0,2*Math.sin(normal)],incident)
  const blocks=[]
  for (let z=0;z<=D+1;z++) {
    const e=eps(z)
    const next=e.map((v,i)=>face(v,eps(z+1)[i]))
    const rows=array(N,i=>{
      const row=array(2*N+1,()=>zero)
      row[i]=scale(tm ? one : e[i],k*k)
      row[N+i]=one
      for (const [j,link] of [[(i+1)%N,plus],[(i+N-1)%N,minus]]) {
        const a=face(e[i],e[j])
        row[j]=add(row[j],mul(a,link))
        row[i]=sub(row[i],a)
      }
      const a=face(e[i],eps(z-1)[i])
      row[i]=sub(row[i],add(a,next[i]))
      if (z===0 || z===D+1) {
        for (let j=0;j<N;j++) row[j]=add(row[j],kernel[(i-j+N)%N])
      }
      if (!z) row[2*N]=drive
      else {
        const previous=blocks[z-1][i]
        for (let j=0;j<N;j++) row[j]=sub(row[j],mul(a,previous[j]))
        row[2*N]=scale(mul(a,previous[N]),-1)
      }
      return row
    })
    const inverse=reduce(rows)
    for (const row of inverse) for (let j=0;j<N;j++) row[j]=mul(row[j],next[j])
    blocks.push(inverse)
  }
  const U=[]
  for (let z=D+1;z>=0;z--) U[z]=blocks[z].map(row=>{
    let v=row[N]
    if (z<=D) for (let j=0;j<N;j++) v=sub(v,mul(row[j],U[z+1][j]))
    return v
  })
  let R=0,T=0,out=0,A=0
  const orders=modes.filter(o=>o.kz!==null).map(({m,kx,kz,q})=>{
    function field(values,front) {
      let sum=zero
      for (let i=0;i<N;i++) sum=add(sum,mul(front ? sub(values[i],incident) : values[i],
        phase(-2*pi*m*((i+0.5)/N-0.5))))
      return scale(mul(sum,phase(-kz/2)),1/N)
    }
    const u=field(U[0],true), v=field(U[D+1],false)
    const Pr=q*abs2(u)/q0, Pt=q*abs2(v)/q0
    R+=Pr
    T+=Pt
    out+=(abs2(u)+abs2(v))*Math.sin(kz)/Math.sin(normal)
    return {m,kx_over_k0:kx,kz_step_rad:kz,
      r:scale(u,tm ? -q/q0 : 1),t:scale(v,tm ? q/q0 : 1),R:Pr,T:Pt}
  })
  // Count the electric-field sites exactly once, including both TM
  // interface half-cells. Conductivity is time-centred in Ampere's law.
  const losses=profiles.map(()=>0)
  for (let z=0;z<=D+1;z++) for (let i=0;i<N;i++) {
    const e=eps(z)[i]
    if (!tm) {
      const term=e[1]*abs2(U[z][i])
      A+=term
      if (term) losses[layer[z-1]]+=term
    }
    else {
      function edge(y,j,link) {
        const f=eps(y)[j]
        const field2=abs2(mul(face(e,f),sub(mul(link,U[y][j]),U[z][i])))
        A+=0.5*(e[1]+f[1])*field2/(k*k)
        if (e[1]) losses[layer[z-1]]+=0.5*e[1]*field2/(k*k)
        if (f[1]) losses[layer[y-1]]+=0.5*f[1]*field2/(k*k)
      }
      edge(z,(i+1)%N,plus)
      if (z<=D) edge(z+1,i,one)
    }
  }
  A*=k/(Math.cos(om)*N*q0)
  const discrete_A=A*Math.cos(om)*k*q0/Math.sin(normal)
  const discrete_balance_error=1-out-discrete_A
  if (![R,T,A,discrete_balance_error].every(Number.isFinite))
    throw new RangeError('Unresolved lattice response')
  const result={R,T,A,orders,balance_error:1-R-T-A,discrete_A,discrete_balance_error}
  if (model.layered) result.layer_absorption=losses.map(x=>x*k/(Math.cos(om)*N*q0))
  if (absorption!==undefined) result.absorption=heat(absorption,{U,N,D,tm,beta,k,h,eps,
    face,layer,q0,normal,A,discrete_A,out,om})
  return result
}

// An independent audit in physical fields. The solve uses a periodic
// envelope, while these bonds use actual phases on both sides of the seam.
function heat(spec,{U,N,D,tm,beta,k,h,eps,face,layer,q0,normal,A,discrete_A,out,om}) {
  const {source,incident_W_m2:I,length_y_m:L,center_m:center}=spec??{}
  const side=h*1e-9, volume=side*side*L, incoming=I*q0*N*side*L
  const positive=x=>Number.isFinite(x) && x>0
  if (typeof source!=='string' || !source.trim() || ![I,L,volume,incoming].every(positive) ||
      !Array.isArray(center) || center.length!==3 || !center.every(Number.isFinite) || N*D>65536)
    throw new RangeError('Provide source, incident_W_m2, length_y_m and center_m for <=65536 cells')
  const spacing_m=[side,L,side], shape=[N,1,D]
  const origin_m=center.map((v,i)=>v-spacing_m[i]*shape[i]/2)
  if (!origin_m.every((x,i)=>Number.isFinite(x+spacing_m[i]*shape[i]) &&
      x+spacing_m[i]/2>x && x+spacing_m[i]*shape[i]>x+spacing_m[i]*(shape[i]-0.5)))
    throw new RangeError('Unresolved grid coordinates')

  const E0=Math.sqrt(2*I*Z0), H0=E0/Z0
  const wrap=i=>(i+N)%N
  const fieldAt=(z,i)=>mul(U[z][wrap(i)],phase(beta*(i+0.5-N/2)))
  const centerField=array(D,z=>array(N,i=>scale(fieldAt(z+1,i),tm ? H0 : E0)))
  const field=tm ? {Hy_A_m:centerField} : {Ey_V_m:centerField}
  // Interface value from the left half of a TM bond. With heterogeneous
  // loss this differs from the mean of the two magnetic field samples.
  function bond(z,i,y,j) {
    const a=eps(z)[wrap(i)], b=eps(y)[wrap(j)], u=fieldAt(z,i)
    const g=mul(face(a,b),sub(fieldAt(y,j),u))
    const mid=add(u,scale(tm ? mul(a,g) : g,0.5))
    const flux=(mid[0]*g[1]-mid[1]*g[0])*incoming/(N*k*q0*Math.cos(om))
    const E=tm ? scale([-g[1],g[0]],(i===j ? -1 : 1)*E0/k) : null
    return {flux,E}
  }
  const xface=array(D,z=>array(N+1,i=>bond(z+1,i-1,z+1,i)))
  const zface=array(D+1,z=>array(N,i=>bond(z,i,z+1,i)))
  if (tm) {
    field.Ex_V_m=zface.map(row=>row.map(f=>f.E))
    field.Ez_V_m=xface.map(row=>row.map(f=>f.E))
  }
  const flux_x_W=xface.map(row=>row.map(f=>f.flux))
  const flux_z_W=zface.map(row=>row.map(f=>f.flux))
  const half_cell_W=tm ? {x_minus:[],x_plus:[],z_minus:[],z_plus:[]} : null
  const power_W=[], generation_W_m3=[], conductivity_S_m=[]
  const layer_W=array(layer.at(-1)+1,()=>0), column_W=array(N,()=>0), depth_W=array(D,()=>0)
  let total_W=0,cell_l1_error_W=0,max_cell_error_W=0,seam_error_W=0
  for (let z=0;z<D;z++) {
    const fx=flux_x_W[z]
    seam_error_W+=Math.abs(fx[0]-fx[N])
    for (let i=0;i<N;i++) {
      const sigma=eps(z+1)[i][2]
      let density=0
      if (tm) {
        const edges={x_minus:xface[z][i],x_plus:xface[z][i+1],
          z_minus:zface[z][i],z_plus:zface[z+1][i]}
        for (const [name,f] of Object.entries(edges)) {
          const part=sigma*abs2(f.E)/4
          density+=part
          half_cell_W[name].push(part*volume)
        }
      } else density=sigma*abs2(centerField[z][i])/2
      const watts=density*volume
      const net=fx[i]-fx[i+1]+flux_z_W[z][i]-flux_z_W[z+1][i]
      const error=Math.abs(net-watts)
      cell_l1_error_W+=error
      max_cell_error_W=Math.max(max_cell_error_W,error)
      power_W.push(watts)
      generation_W_m3.push(density)
      conductivity_S_m.push(sigma)
      total_W+=watts
      column_W[i]+=watts
      depth_W[z]+=watts
      layer_W[layer[z]]+=watts
    }
  }
  const discrete_scale=k*q0*Math.cos(om)/Math.sin(normal)
  const mapping_error_W=total_W-A*incoming
  const flux_error_W=(1-out)*incoming/discrete_scale-total_W
  if (![E0,total_W,cell_l1_error_W,seam_error_W,mapping_error_W,flux_error_W].every(Number.isFinite) ||
      !positive(discrete_scale) || !generation_W_m3.every(Number.isFinite))
    throw new RangeError('Unresolved local absorption')
  const grid={frame:'bench',origin_m,shape,spacing_m,generation_W_m3}
  return {source,incident_W_m2:I,length_y_m:L,center_m:center,incident_period_W:incoming,
    grid,field,incident_E_V_m:E0,incident_H_A_m:H0,cell_volume_m3:volume,conductivity_S_m,
    power_W,half_cell_W,total_W,layer_W,column_W,depth_W,flux_x_W,flux_z_W,
    discrete_scale,discrete_A,mapping_error_W,flux_error_W,cell_l1_error_W,max_cell_error_W,seam_error_W}
}
