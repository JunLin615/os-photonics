'use strict'

const iterate = require('../os_photonics/voxeliter.cjs')
const direct = require('../os_photonics/voxel.cjs')
const mie = require('../os_photonics/mie.cjs')

function near(actual,expected,tol) {
  if (!(Math.abs(actual-expected)<=tol)) throw new Error('Got '+actual+', expected '+expected)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected iterative solver status')
}

const small = {
  wavelength_nm:532,pitch_nm:20,background_n:1.1,polarization:[1,[0,1],0],
  cells:[{ijk:[0,0,0],n:1.5},{ijk:[1,0,0],n:[1.4,0.01]},{ijk:[0,1,1],n:[1.2,0.03]}],
  fields:true,restart:2,rtol:1e-12
}
const dense = direct(small)
const solution = iterate(small)
check(solution.status==='converged' && solution.iterations>small.restart)
check(solution.residual<=small.rtol)
near(solution.history.at(-1).residual,solution.residual,0)
for (const channel of ['extinction_nm2','scattering_nm2','absorption_nm2']) {
  near(solution[channel],dense[channel],1e-10)
}
for (const [i,m] of dense.moments.entries()) {
  const approx = solution.moments[i]
  m.exciting.flat().forEach((v,j) => near(approx.exciting.flat()[j],v,1e-12))
  m.moment_nm3.flat().forEach((v,j) => near(approx.moment_nm3.flat()[j],v,1e-9))
}
dense.far_field[37].F_nm.flat().forEach((v,j) =>
  near(solution.far_field[37].F_nm.flat()[j],v,1e-12))

const short = iterate({...small,max_iterations:1})
check(short.status==='iteration_limit' && short.residual>small.rtol)
check(!('scattering_nm2' in short))
const undersampled = iterate({...small,polar_nodes:2,azimuth_nodes:3})
check(undersampled.status==='power_unresolved' && undersampled.residual<=small.rtol)
const transparent = iterate({...small,cells:[{ijk:[0,0,0],n:1.1}]})
near(transparent.iterations,0,0)
near(transparent.scattering_nm2,0,1e-26)

// The first center-inclusion sphere skipped by the direct 64-cell budget.
// Rescale to the exact volume of a radius 50 nm sphere in vacuum.
const cells = [], n = [1.5,0.01], radius_nm = 50, wavelength_nm = 532
for (let i=-2; i<=2; i++) for (let j=-2; j<=2; j++) for (let k=-2; k<=2; k++) {
  if (i*i+j*j+k*k<=2.5**2) cells.push({ijk:[i,j,k],n})
}
near(cells.length,81,0)
const pitch_nm = radius_nm*Math.cbrt(4*Math.PI/(3*cells.length))
const sphere = {wavelength_nm,pitch_nm,cells}
const skipped = iterate({...sphere,max_cells:64})
check(skipped.status==='over_budget' && skipped.matvecs===0 && skipped.residual===null)
const grid = iterate(sphere)
const exact = mie({wavelength_nm,radius_nm,n})
check(grid.status==='converged' && grid.residual<=1e-10)
near(grid.diagnostics.volume_nm3,4*Math.PI*radius_nm**3/3,1e-8)
near(grid.balance_error_nm2/exact.extinction_nm2,0,1e-9)
for (const key of ['extinction_nm2','scattering_nm2','absorption_nm2']) {
  near(grid[key]/exact[key],1,0.01)
}

{
  const q={wavelength_nm:532,force_irradiance_W_m2:1000,counter:{amplitude:[0,1]},
    sphere:{radius_nm:150,diameter_cells:3,n:[1.5,.01]}}
  const a=iterate(q)
  const b=iterate({...q,counter:{amplitude:[0,-1]}})
  const c=iterate({...q,counter:{amplitude:[-1,0]},sphere:{...q.sphere,center_nm:[0,0,532/8]}})
  const m=a.momentum
  check(m.longitudinal_N<0&&m.recoil_grid_change_N<1e-31)
  near(m.longitudinal_N,-b.momentum.longitudinal_N,1e-29)
  near(m.longitudinal_N,c.momentum.longitudinal_N,1e-29)
  near(a.absorption_nm2,b.absorption_nm2,1e-7)
  near(m.extinction_by_wave_nm2.reduce((x,y)=>x+y),a.extinction_nm2,1e-8)
  const one=iterate({wavelength_nm:532,pitch_nm:20,cells:[{ijk:[0,0,0],n:[1.5,.01]}],
    force_irradiance_W_m2:1000})
  near(one.momentum.longitudinal_N,one.extinction_nm2*1e-15/299792458,1e-34)
  check(!iterate({...q,max_iterations:0}).momentum)
}

// Integrate G_xy(r'-r)*(z'-z) and G_xx(r'-r)*(x'-x) on rays
// from the first point. The density difference removes the singularity.
{
  const k=1.3,f=Math.PI/6
  const sites=Array.from({length:8},(_,i)=>({
    point:[0,1,2].map(j=>.5+((i>>j)&1?-.35:.35)),fill:f}))
  const H=require('../os_photonics/sphereLinear.cjs')(sites,k,2)
  const polar=iterate.quadrature(24),radial=iterate.quadrature(10)
  const A=t=>(t*t-1)*Math.cos(t)-t*Math.sin(t)
  const B=t=>(3-t*t)*Math.cos(t)+3*t*Math.sin(t)
  for(const [m,n,l] of [[0,0,0],[0,1,1],[0,1,2]]){
    let exact=0,discrete=0
    const p=new Float64Array(48),y=p.slice()
    sites.forEach(({point},i)=>{
      p[6*i+2*n]=f*(point[l]-.5)
      if(!i)return
      const u=point.map(v=>v-.85),r=Math.hypot(...u)
      discrete+=f*u[l]*(A(k*r)*(m===n)+B(k*r)*u[m]*u[n]/(r*r))/r**3
    })
    H(p,y)
    for(const {mu,weight} of polar)for(let j=0;j<48;j++){
      const s=Math.sqrt(1-mu*mu),phi=2*Math.PI*j/48
      const u=[s*Math.cos(phi),s*Math.sin(phi),mu]
      const b=.35*(u[0]+u[1]+u[2])
      const length=Math.sqrt(b*b+1-3*.35**2)-b
      for(const v of radial){
        const t=k*length*(v.mu+1)/2
        exact+=weight*2*Math.PI/48*v.weight*length/2*u[l]*
          (A(t)*(m===n)+B(t)*u[m]*u[n])
      }
    }
    near(discrete-y[2*m],exact,1e-11)
  }
}

// Check individual Cartesian moments independently of the six
// symmetric invariants used in the site adjustment.
{
  const s=iterate({wavelength_nm:532,sphere:{diameter_cells:6,radius_nm:1,n:1,match_sixth:true}})
  const volume=s.sphere.occupied_nm3
  for(const [a,b,c,want] of [[2,0,0,1/5],[2,2,0,1/35],[0,0,4,3/35],
    [6,0,0,1/21],[4,2,0,1/105],[2,2,2,1/315],[1,2,3,0]]){
    const value=s.moments.reduce((sum,{center_nm:[x,y,z],material_volume_nm3:v})=>
      sum+v*x**a*y**b*z**c,0)/volume
    near(value,want,1e-12)
  }
}

// For two symmetric shells, the constant projection cancels when
// comparing two sites. Integrate the nonsingular density difference
// along rays to the actual sphere surface, independently of the series.
{
  const k=1.42,f=Math.PI/12,sites=[]
  for(const a of [.12,.35])for(let i=0;i<8;i++)
    sites.push({point:[0,1,2].map(j=>.5+((i>>j)&1?a:-a)),fill:f})
  const H=require('../os_photonics/sphereRadial.cjs')(sites,k,2)
  const polar=iterate.quadrature(24),radial=iterate.quadrature(10)
  const A=t=>(t*t-1)*Math.cos(t)-t*Math.sin(t)
  const B=t=>(3-t*t)*Math.cos(t)+3*t*Math.sin(t)
  const p=new Float64Array(96),y=p.slice(),constant=p.slice()
  sites.forEach(({point},i)=>{
    p[6*i]=f*point.reduce((s,x)=>s+(x-.5)**2,0)
    constant[6*i]=f
  })
  H(constant,y)
  for(const v of y)near(v,0,1e-12)
  H(p,y)
  function error(i,m){
    const v=sites[i].point.map(x=>x-.5)
    let exact=0,discrete=0
    sites.forEach(({point},j)=>{
      if(i===j)return
      const u=point.map((x,l)=>x-.5-v[l]),r=Math.hypot(...u)
      discrete+=(p[6*j]-p[6*i])*(A(k*r)*(m===0)+B(k*r)*u[m]*u[0]/(r*r))/r**3
    })
    for(const {mu,weight} of polar)for(let j=0;j<48;j++){
      const s=Math.sqrt(1-mu*mu),phi=2*Math.PI*j/48
      const u=[s*Math.cos(phi),s*Math.sin(phi),mu]
      const b=v.reduce((sum,x,l)=>sum+x*u[l],0)
      const length=Math.sqrt(b*b+1-Math.hypot(...v)**2)-b
      for(const node of radial){
        const r=length*(node.mu+1)/2
        exact+=weight*2*Math.PI/48*node.weight*length/2*(2*b+r)*
          (A(k*r)*(m===0)+B(k*r)*u[m]*u[0])
      }
    }
    return discrete-y[6*i+2*m]-exact
  }
  for(const m of [0,1])near(error(0,m),error(8,m),1e-10)
}

// Direct solid angle and radial integration of f(r')-f(r), f harmonic.
{
  const correction=require('../os_photonics/sphereHarmonic.cjs')
  const polar=iterate.quadrature(24),radial=iterate.quadrature(10)
  const k=1.42,v=[.27,-.15,.33]
  for(const H of [[[1,0,0],[0,-1,0],[0,0,0]],[[0,1,0],[1,0,0],[0,0,0]]]){
    const exact=correction.harmonic(H,v,k,k)
    const sums=new Float64Array(9)
    for(const {mu,weight} of polar)for(let j=0;j<48;j++){
      const s=Math.sqrt(1-mu*mu),phi=2*Math.PI*j/48
      const u=[s*Math.cos(phi),s*Math.sin(phi),mu]
      const b=v.reduce((sum,x,l)=>sum+x*u[l],0)
      const length=Math.sqrt(b*b+1-Math.hypot(...v)**2)-b
      for(const node of radial){
        const r=length*(node.mu+1)/2,t=k*r
        const A=(t*t-1)*Math.cos(t)-t*Math.sin(t)
        const B=(3-t*t)*Math.cos(t)+3*t*Math.sin(t)
        let delta=0
        for(let m=0;m<3;m++)for(let n=0;n<3;n++)
          delta+=H[m][n]*u[m]*(2*v[n]+r*u[n])
        const w=weight*2*Math.PI/48*node.weight*length/2*delta
        for(let m=0;m<3;m++)for(let n=0;n<3;n++)
          sums[3*m+n]+=w*(A*(m===n)+B*u[m]*u[n])
      }
    }
    for(let i=0;i<9;i++)near(sums[i],exact.flat()[i],1e-10)
  }
  const sites=[]
  for(const a of [.18,.32])for(const x of [-a,0,a])for(const y of [-a,0,a])
    for(const z of [-a,0,a])if(x||y||z)sites.push({point:[x+.5,y+.5,z+.5],fill:a})
  const apply=correction(sites,k,2)
  const a=new Float64Array(sites.length*6),b=a.slice(),u=a.slice(),v2=a.slice()
  for(let i=0;i<a.length;i++){
    a[i]=Math.cos(.21*i)
    b[i]=Math.sin(.14*i)
  }
  apply(a,u)
  apply(b,v2)
  near(a.reduce((s,x,i)=>s+x*v2[i],0),b.reduce((s,x,i)=>s+x*u[i],0),1e-9)
  for(const f of [v=>1,v=>v[0],v=>v.reduce((s,x)=>s+x*x,0)]){
    a.fill(0)
    u.fill(0)
    sites.forEach(({point,fill},i)=>a[6*i+2]=fill*f(point.map(x=>x-.5)))
    apply(a,u)
    for(const x of u)near(x,0,1e-10)
  }
}

// The cache is per solve. Preserve traversal and arithmetic across restarts.
for(const bytes of [1,55,56,113,168,100000]){
  const trial=iterate({...small,pair_cache_bytes:bytes})
  near(trial.budget.pair_cache_bytes,56*Math.min(3,Math.floor(bytes/56)),0)
  for(const key of ['history','moments','far_field'])
    check(JSON.stringify(trial[key])===JSON.stringify(solution[key]))
}

// A zero material trial reduces the defect to the incident field.
// Masking a half-space then agrees with driving that half alone.
{
  const q={wavelength_nm:532,sphere:{radius_nm:70,n:[1.5,.01],diameter_cells:4},rtol:1e-12}
  const base=iterate(q)
  const rows=base.moments.map(({ijk})=>({ijk,E:[[0,0],[0,0],[0,0]],selected:ijk[0]<2}))
  const result=iterate({...q,defect_probe:rows.slice().reverse()})
  const {selected,complement}=result.defect_probe
  check(selected.status==='converged'&&complement.status==='converged')
  const masked=iterate.focus(q,([x,y,z])=>{
    const t=2*Math.PI*z/532
    return [x<0?[Math.cos(t),Math.sin(t)]:[0,0],[0,0],[0,0]]
  })
  for(const [i,m] of base.moments.entries()){
    selected.delta_E[i].flat().forEach((v,j)=>{
      near(v,masked.moments[i].material_field.flat()[j],1e-11)
      near(v+complement.delta_E[i].flat()[j],m.material_field.flat()[j],1e-10)
    })
  }
  near(result.extinction_nm2,base.extinction_nm2,0)
  let rejected=false
  try{iterate({...q,defect_probe:rows.map(()=>rows[0])})}catch{rejected=true}
  check(rejected)
}
