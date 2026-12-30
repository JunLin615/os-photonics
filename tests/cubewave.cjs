'use strict'
const wave=require('../os_photonics/cubewave.cjs')
function check(ok,msg) { if(!ok) throw Error(msg) }
function near(a,b,tol) { check(Math.abs(a-b)<tol, [a,b,tol].join(' ')) }
const bar=(d,n=[1.8,.02],wavelength_nm=532)=>({wavelength_nm,pitch_nm:40/d,
  cells:Array.from({length:2*d**3},(_,i)=>({ijk:[Math.floor(i/(d*d)),Math.floor(i/d)%d,i%d],n}))})

// Electrostatic surface-charge energy of opposite unit square end caps.
// Fold to one octant, integrate radius analytically, midpoint in angle.
function prism(L) {
  const step=Math.PI/4/4096
  let sum=0
  for(let j=0;j<4096;j++) {
    const c=Math.cos((j+.5)*step),s=Math.sin((j+.5)*step),r=1/c,v=Math.hypot(L,r)
    const self=r-(c+s)*r*r/2+c*s*r**3/3
    const mutual=v-L-(c+s)*(r*v-L*L*Math.asinh(r/L))/2+
      c*s*(v**3/3-L*L*v+2*L**3/3)
    sum+=self-mutual
  }
  return sum*step*8/(2*Math.PI*L)
}
near(prism(1),1/3,1e-8)
const nx=prism(2),t=.0002,chi=.001
for(const a of [0,1]) {
  const polarization=a?[0,1,0]:[1,0,0]
  const r=wave({...bar(1,Math.sqrt(1+chi),2*Math.PI*40/t),polarization})
  const E=r.moments[0].material_field[a][0]
  near((Math.sin(t/2)/(t/2)/E-1)/chi,a?(1-nx)/2:nx,1e-6)
  near(r.absorption_nm2,0,1e-20)
  check(r.status==='computed','static limit')
}
const x=wave(bar(1)), y=wave({...bar(1),polarization:[0,1,0]}),fine=wave(bar(2))
for(const r of [x,y,fine]) {
  check(r.status==='computed'&&!r.diagnostics.grid_refinement_verified,'accuracy scope')
  near(r.diagnostics.residual,0,1e-11)
  near(r.extinction_nm2,r.scattering_nm2+r.absorption_nm2,1e-7)
  near(r.moments.reduce((a,m)=>a+m.absorption_nm2,0),r.absorption_nm2,1e-10)
}
near(x.scattering_nm2,43.301813,1e-5)
near(y.scattering_nm2,23.848677,1e-5)
near(fine.absorption_nm2,61.598615,1e-5)
function diagonal(sign) {
  const input=bar(1)
  input.cells[1].ijk=[1,sign,0]
  return wave(input).moments[0].material_field[1][0]
}
check(diagonal(1)>0.01,'cross coupling')
near(diagonal(1),-diagonal(-1),1e-12)
near(wave(bar(1,1)).extinction_nm2,0,1e-20)
check(wave({...bar(1),nodes:2}).status==='unresolved','poor quadrature')
let rejected=false
try {wave({...bar(1),cells:[{ijk:[0,0,0],n:1.4,fill:.2}]})} catch(e) {rejected=e instanceof RangeError}
check(rejected,'partial volume')

// At infinitesimal loss the incident |E|² is one throughout a cube.
// Test at finite kd where the constant basis incurs sinc² attenuation.
const weak={...bar(1),pitch_nm:120,nodes:3,cells:[{ijk:[0,0,0],n:[1,1e-6]}]}
const loss=2*Math.PI/532*120**3*2e-6
near(wave({...weak,basis:'incident'}).absorption_nm2/loss,1,1e-6)
check(wave(weak).absorption_nm2/loss<.85,'finite-cell bias')
const tilt=wave({...bar(1),basis:'incident',direction:[.6,0,.8],polarization:[.8,0,-.6]})
check(tilt.status==='computed'&&tilt.diagnostics.balance<1e-10,'tilted carrier optical theorem')

// Matched host has exact continuum field exp(i k z). Orthogonal
// projection on the nested half-cubes obeys Pythagoras analytically.
const spatial={...weak,spatial_check:true,nodes:2,cells:[{ijk:[0,0,0],n:1}]}
const kd=2*Math.PI*120/532,sinc=x=>Math.sin(x)/x
const projected=wave(spatial).diagnostics.spatial
near(projected.projected_rms,Math.sqrt(sinc(kd/4)**2-sinc(kd/2)**2),1e-12)
const exactError=Math.sqrt(1-sinc(kd/2)**2)/sinc(kd/2)
check(projected.estimated_relative_floor<exactError,'lower estimate')
const exact=wave({...spatial,basis:'incident'})
near(exact.diagnostics.spatial.projected_rms,0,1e-12)
check(exact.diagnostics.spatial.status==='inconclusive','no convergence claim')

// A nearly exact energy balance can coexist with a large subcell residual.
const strong=wave({...spatial,nodes:5,cells:[{ijk:[0,0,0],n:[3,.1]}]})
check(strong.status==='unresolved'&&strong.diagnostics.balance<1e-10,'spatial rejection')
const screen=strong.diagnostics.spatial
check(screen.status==='exceeds_tolerance'&&screen.parent_rms<1e-10,'Galerkin orthogonality')
near(screen.estimated_relative_floor,.09661554,1e-7)

// A mixed pair must average the receiver, sum the source, and account
// for the eight volumes separately in optical work and loss.
const pair={"task":"cubewave","wavelength_nm":532,"pitch_nm":80,"cells":[{"ijk":[0,0,0],"n":[3,0.1]},{"ijk":[1,0,0],"n":[1.3,0.02]}],"refine_ijk":[[0,0,0]]}
const local=wave({...pair,nodes:4})
const [split,whole]=local.moments
check(local.status==='computed'&&local.diagnostics.leaf_cells===9,'mixed solve')
near(local.balance_error_nm2,0,1e-7)
near(split.children.reduce((s,m)=>s+m.absorption_nm2,0)+whole.absorption_nm2,
  local.absorption_nm2,1e-10)
near(local.absorption_nm2,1041.059528,1e-5)
near(split.children[0].center_nm[0],-20,1e-12)
near(split.children[7].center_nm[0],20,1e-12)
let invalid=false
try { wave({...pair,refine_ijk:[[0,0,1]]}) } catch(e) { invalid=e instanceof RangeError }
check(invalid,'reject unoccupied refinement')

// An independent global subdivision must recover the signed dual sum.
// The larger raw residual and the larger absorption work need not coincide.
const goalInput={...pair,refine_ijk:[],nodes:4,spatial_check:true,absorption_goal:true}
const dualRun=wave(goalInput),report=dualRun.diagnostics.spatial
const uniform=wave({...pair,nodes:4,refine_ijk:pair.cells.map(c=>c.ijk)})
near(report.goal.delta_nm2,uniform.absorption_nm2-dualRun.absorption_nm2,1e-8)
near(report.goal.closure_nm2,0,1e-9)
check(report.cells[0].residual_rms<report.cells[1].residual_rms&&
  report.cells[0].absorption_work_nm2>report.cells[1].absorption_work_nm2,'goal ordering')
const carrier={...goalInput,cells:pair.cells.slice(0,1),basis:'incident',
  direction:[.6,0,.8],polarization:[.8,0,-.6],background_n:1.2}
const nested=wave(carrier)
const direct=wave({...carrier,pitch_nm:40,origin_nm:[-20,-20,-20],absorption_goal:false,
  spatial_check:false,cells:Array.from({length:8},(_,i)=>({ijk:[i>>2,i>>1&1,i&1],n:[3,.1]}))})
near(nested.diagnostics.spatial.goal.delta_nm2,direct.absorption_nm2-nested.absorption_nm2,1e-8)
near(nested.diagnostics.spatial.goal.closure_nm2,0,1e-9)
near(wave({...spatial,absorption_goal:true}).diagnostics.spatial.goal.delta_nm2,0,1e-14)

const weightTest={...goalInput,goal_weights:[Array(8).fill(1),Array(8).fill(-1)]}
const signed=wave(weightTest).diagnostics.spatial.goal
const difference=r=>r.moments[0].absorption_nm2-r.moments[1].absorption_nm2
near(signed.delta_nm2,difference(uniform)-difference(dualRun),1e-8)
near(signed.closure_nm2,0,1e-9)
let badWeights=false
try { wave({...goalInput,goal_weights:[[0]]}) } catch(e) { badWeights=e instanceof RangeError }
check(badWeights,'weight dimension')

// Vary basis phase, normalized pitch and quadrature in one process.
// Compare each warmed evaluation with an independent kernel instance.
const cubePath=require.resolve('../os_photonics/cubewave.cjs')
for(const extra of [{},{wavelength_nm:570},{basis:'incident'},
    {basis:'incident',direction:[0,0,-1]},{nodes:4},{pitch_nm:50}]) {
  const trial={...pair,refine_ijk:[],nodes:3,...extra}
  const warm=wave(trial)
  delete require.cache[cubePath]
  const cold=require(cubePath)(trial)
  check(JSON.stringify(warm)===JSON.stringify(cold),'geometry cache isolation')
}

// The unrefined neighbor is index matched. Its field is the conjugate
// carrier projection of the explicit eight half-pitch test averages.
const joined={...pair,basis:'incident',nodes:2,rtol:.01,background_n:1.2,
  direction:[.6,0,.8],polarization:[.8,0,-.6]}
const coupled=wave(joined)
check(coupled.status==='computed'&&coupled.diagnostics.balance<1e-6,'carrier mixed work')
const matched={...joined,cells:[pair.cells[0],{ijk:[1,0,0],n:1.2}]}
const coarseSide=wave(matched)
const tiled=wave({...matched,refine_ijk:[[0,0,0],[1,0,0]]})
const explicit=wave({...matched,pitch_nm:40,origin_nm:[-20,-20,-20],refine_ijk:[],
  cells:Array.from({length:16},(_,i)=>({ijk:[i>>2,i>>1&1,i&1],n:i<8?[3,.1]:1.2}))})
near(tiled.absorption_nm2,explicit.absorption_nm2,1e-9)
near(tiled.scattering_nm2,explicit.scattering_nm2,1e-9)
for(let h=0;h<2;h++) {
  const p=tiled.moments[h],section=explicit.moments.slice(h*8,h*8+8)
  for(let l=0;l<3;l++) for(let a=0;a<2;a++) {
    for(const key of ['material_field','phase_coefficient_nm3','moment_nm3']) {
      const sum=section.reduce((s,m)=>{
        const [x,y,z]=m.center_nm
        const angle=2*Math.PI*1.2/532*(.6*(x-80*h)+.8*z)
        const [re,im]=m[key][l]
        if(key==='moment_nm3') return s+m[key][l][a]
        return s+(a?im*Math.cos(angle)-re*Math.sin(angle):re*Math.cos(angle)+im*Math.sin(angle))
      },0)
      near(p[key][l][a],key==='material_field'?sum/8:sum,1e-9)
    }
    near(p.material_field[l][a],coarseSide.moments[h].material_field[l][a],1e-11)
  }
}

// By symmetry the constant self block is scalar. A single resonant axis
// at 45 degrees to x must take exactly half the power of an isotropic cube.
{
  const frequency=532,host=1.2
  const spec={source:'synthetic',epsilon_inf:host**2,valid_nm:[500,600],
    terms:[{axis:[1,1,0],term:[.1,frequency,.2]}]}
  const drive={wavelength_nm:frequency,pitch_nm:40,background_n:host}
  const ijk=[0,0,0]
  const n=Math.sqrt((Math.hypot(host**2,.5)+host**2)/2)
  const ref=wave({...drive,cells:[{ijk,n:[n,.25/n]}]})
  const tilted=wave({...drive,cells:[{ijk,oriented_lorentz:spec}]})
  for(const key of ['absorption_nm2','scattering_nm2','extinction_nm2'])
    near(2*tilted[key],ref[key],1e-9)
  for(const k of [0,1]) {
    const p=tilted.moments[0].moment_nm3
    near(p[0][k],p[1][k],1e-10)
    near(p[0][k]*2,ref.moments[0].moment_nm3[0][k],1e-9)
  }
  const dark=wave({...drive,cells:[{ijk,oriented_lorentz:spec}],polarization:[1,-1,0]})
  check(dark.absorption_nm2<1e-20&&dark.scattering_nm2<1e-20,'null axis')
  for(const args of [{absorption_goal:true},{cells:[{ijk,oriented_lorentz:spec,n:1.2}]}]) {
    let failed=false
    try{wave({...drive,cells:[{ijk,oriented_lorentz:spec}],...args})}catch{failed=true}
    check(failed,'ambiguous material or missing spatial check')
  }
}

// Vacuum momentum balance. Two y dipoles separated by a quarter wave.
{
  const setup={"wavelength_nm":640,"pitch_nm":4,"force_irradiance_W_m2":1000,"cells":[{"ijk":[0,0,0],"n":1.6},{"ijk":[40,0,0],"n":[1.4,0.4]}],"polarization":[0,1,0]}
  const a=wave(setup),mirror=wave({...setup,cells:setup.cells.map(c=>({...c,ijk:[-c.ijk[0],0,0]}))})
  const [p,q]=a.moments.map(m=>m.moment_nm3[1]),k=2*Math.PI/640
  // Azimuth around x integrates 1-uy² to pi*(1+ux²).
  let integral=0
  for(let j=0;j<4096;j++){
    const x=(j+.5)/4096
    integral+=x*(1+x*x)*Math.sin(Math.PI*x/2)/4096
  }
  const point=4*Math.PI*k**4*(q[1]*p[0]-q[0]*p[1])*integral
  // Cube sinc² differs from unity by at most (kd)^2/12.
  const m=a.momentum
  check(a.status==="computed"&&point>0&&m.force_N[0]<0,"radiation direction")
  near(m.scattered_first_nm2[0]/point,1,(4*k)**2/12+1e-7)
  near(m.force_N[0]/mirror.momentum.force_N[0],-1,1e-10)
  near(m.longitudinal_N*299792458/1e-15,a.extinction_nm2,1e-11)
  for(const basis of ["constant","incident"]){
    const unit=wave({...setup,basis,cells:setup.cells.slice(0,1)})
    check(unit.momentum.longitudinal_N>0,"passive longitudinal momentum")
    near(unit.momentum.force_N[2],unit.momentum.longitudinal_N,1e-33)
  }
  let rejected=false
  try{wave({...setup,background_n:1.33})}catch(e){rejected=/vacuum/.test(e.message)}
  check(rejected,"unsupported host")
}

// Signed, uncompressed displacement reference (ac0e0f2). Check field
// observables after reversing transverse offsets with a nonzero carrier.
{
  const q={"wavelength_nm":532,"pitch_nm":48,"nodes":4,"force_irradiance_W_m2":1000,"basis":"incident","cells":[{"ijk":[0,0,0],"n":[1.8,0.03]},{"ijk":[1,-1,0],"n":[1.3,0.02]},{"ijk":[0,1,-1],"n":[1.7,0.02]}]}
  for(const [setup,expected] of [
    [q,[.7673869005757648,-8.00990831468949,8.343750396312403]],
    [{...q,direction:[.6,0,.8],polarization:[.8,0,-.6]},
      [5.206570758928462,-9.557463565608057,7.4493434020400615]],
    [{...q,direction:[1,0,0],polarization:[0,1,0]},
      [6.714262403402368,-2.954043979003313,1.882463097631138]]
  ]) {
    const v=wave(setup)
    v.momentum.scattered_first_nm2.forEach((a,i)=>near(a,expected[i],1e-9))
  }
}

{
  const q={"wavelength_nm":532,"pitch_nm":48,"nodes":4,"force_irradiance_W_m2":1000,"basis":"incident","cells":[{"ijk":[0,0,0],"n":[1.8,0.03]},{"ijk":[1,-1,0],"n":[1.3,0.02]},{"ijk":[0,1,-1],"n":[1.7,0.02]}]}
  const direction=[1,-1,1].map(x=>x/Math.sqrt(3)),polarization=[Math.SQRT1_2,Math.SQRT1_2,0]
  const a=wave({...q,direction,polarization})
  near(a.absorption_nm2,130.6245156878822,1e-9)
  ;[8.580302127766002,-12.062262612860959,8.885650440906977].forEach(
    (v,i)=>near(a.momentum.scattered_first_nm2[i],v,1e-9))
  check(a.diagnostics.blocks===5,"signed carrier permutation")
}

// Counterpropagating beams have equal irradiance but a signed gradient.
{
  const q={"wavelength_nm":640,"pitch_nm":4,"force_irradiance_W_m2":1000,"cells":[{"ijk":[0,0,0],"n":1.6}],"polarization":[0,1,0],"counter":{"amplitude":[0,1]}}
  const f=wave(q),m=f.momentum
  const chi=1.6**2-1
  const staticForce=2*(2*Math.PI/640)*4**3*chi/(1+chi/3)*1e-15/299792458
  near(m.longitudinal_N/staticForce,1,5e-5)
  const [a,b]=m.extinction_by_wave_nm2
  check(a>0&&b<0,"directional extinction sign")
  near((a+b)/f.scattering_nm2,1,1e-8)
  const at=z=>wave({...q,origin_nm:[0,0,z]}).momentum.longitudinal_N
  near(at(160)/m.longitudinal_N,-1,1e-11)
  near(at(80)/m.longitudinal_N,0,1e-11)
  const orth=wave({...q,counter:{amplitude:[0,1],polarization:[1,0,0]}})
  near(orth.momentum.longitudinal_N/m.longitudinal_N,0,1e-11)
  let rejected=false
  try{wave({...q,counter:{amplitude:[-1,0]}})}catch(e){rejected=/cancellation/.test(e.message)}
  check(rejected,"dark cell average")
}

{
  const h=Math.SQRT1_2, indices=[[1.5,.01],[2,.1],1.3]
  const principal={source:'synthetic tilted axes',wavelength_nm:532,indices,
    axes:[[h,h,0],[-h,h,0],[0,0,1]]}
  const sample=material=>wave({pitch_nm:15,wavelength_nm:532,
    cells:[{ijk:[0,0,0],...material}]})
  const r=sample({principal}), m=r.moments[0]
  const [a,b]=indices.map(n=>sample({n}))
  check(m.principal_source===principal.source,'tensor provenance')
  near(m.principal_nm2[0],a.absorption_nm2/2,1e-10)
  near(m.principal_nm2[1],b.absorption_nm2/2,1e-10)
  near(m.principal_nm2[2],0,1e-12)
  for(const k of [0,1]){
    const x=a.moments[0].moment_nm3[0][k], y=b.moments[0].moment_nm3[0][k]
    near(m.moment_nm3[0][k],(x+y)/2,1e-8)
    near(m.moment_nm3[1][k],(x-y)/2,1e-8)
  }
  let conflict=false
  try{sample({principal,n:1.5})}catch(e){conflict=e instanceof RangeError}
  check(conflict,'conflicting principal tensor')
  for(const change of [{source:' '},{wavelength_nm:531},{axes:[[1,0,0],[h,h,0],[0,0,1]]},
    {indices:[1,1,[1,-.1]]}]){
    let bad=false
    try{sample({principal:{...principal,...change}})}catch(e){bad=e instanceof RangeError}
    check(bad,'invalid principal tensor')
  }
}

{
  const cells=Array.from({length:8},(_,i)=>({ijk:[i%2,(i>>1)%2,i>>2],n:[1.5,.01]}))
  const q={cells,pitch_nm:45,wavelength_nm:532,counter:{amplitude:[0,1]},force_irradiance_W_m2:1000}
  const full=wave(q),fold=wave({...q,mirror_xy:true})
  check(fold.diagnostics.independent_cells===2&&fold.diagnostics.residual<1e-12,'expanded residual')
  near(fold.momentum.longitudinal_N/full.momentum.longitudinal_N,1,1e-11)
  full.moments.forEach((m,i)=>m.material_field.flat().forEach((v,k)=>
    near(v,fold.moments[i].material_field.flat()[k],1e-11)))
  for(const change of [{cells:cells.slice(1)},{polarization:[0,1,0]},
    {cells:[{...cells[0],n:1.51},...cells.slice(1)]}]){
    let bad=false
    try{wave({...q,...change,mirror_xy:true})}catch(e){bad=e instanceof RangeError}
    check(bad,'invalid mirror sector')
  }
}

{
  const q={wavelength_nm:532,force_irradiance_W_m2:1000,axial_torque:true,pitch_nm:20,
    polarization:[[1,0],[0,1],0],cells:[{ijk:[0,0,0],n:[1.5,.01]}]}
  for(const sign of [-1,1]){
    const r=wave({...q,polarization:[[1,0],[0,sign],0]})
    const a=r.momentum.axial_torque
    check(r.status==='computed','circular torque')
    near(a.extinction_nm2,sign*r.extinction_nm2,1e-12)
    near(a.scattering_by_m_nm2.reduce((s,v)=>s+v,0),r.scattering_nm2,1e-14)
    near(a.scattering_by_m_nm2[sign-a.first_m],r.scattering_nm2,1e-14)
    const omega=2*Math.PI*299792458/532e-9
    near(a.torque_N_m*omega/(1e-15*r.absorption_nm2),sign,1e-11)
  }
  const pair={...q,pitch_nm:55,polar_nodes:16,
    cells:[{ijk:[0,0,0],n:1.5},{ijk:[1,0,0],n:[2,.05]}]}
  const a=wave(pair),b=wave({...pair,origin_nm:[0,80,0]})
  check(a.status==='computed'&&b.status==='computed','translated torque')
  const shift=b.momentum.axial_torque.torque_N_m-a.momentum.axial_torque.torque_N_m
  near(shift/(-80e-9*a.momentum.force_N[0]),1,1e-9)
}

{
  const base={pitch_nm:55,wavelength_nm:532,force_irradiance_W_m2:1000,
    torque_origin_nm:[0,0,0],cells:[{ijk:[0,0,0],n:1.5},{ijk:[1,0,0],n:[2,.05]}]}
  const axial=wave({...base,polarization:[[1,0],[0,1],0],axial_torque:true,polar_nodes:16})
  check(axial.status==='computed','axial torque quadrature')
  near(axial.momentum.torque.torque_N_m[2]/axial.momentum.axial_torque.torque_N_m,1,1e-11)
  const off={...base,direction:[.6,0,.8],polarization:[0,1,0]}
  const O=[11,37,-25]
  for(const q of [off,{...off,basis:'incident'},{...off,counter:{amplitude:[0,1]}}]){
    const r=wave(q),s=wave({...q,torque_origin_nm:O})
    check(r.status==='computed'&&s.status==='computed','oblique torque')
    const F=r.momentum.force_N
    r.momentum.torque.torque_N_m.forEach((x,a)=>{
      const i=(a+1)%3,j=(a+2)%3
      near(x-s.momentum.torque.torque_N_m[a],1e-9*(O[i]*F[j]-O[j]*F[i]),1e-40)
    })
  }
  // Rotate the incident wave about y holding the induced moment fixed.
  const r=wave({...off,pitch_nm:95,nodes:6,cells:[{ijk:[0,0,0],n:1.4}]})
  const k=2*Math.PI/532,a=Math.asin(.6),h=1e-5
  const sinc=x=>Math.sin(x)/x
  const average=x=>sinc(k*95*Math.sin(x)/2)*sinc(k*95*Math.cos(x)/2)
  const derivative=(average(a+h)-average(a-h))/(2*h)
  near(r.momentum.torque.extinction_nm2[1],-4*Math.PI*k*derivative*r.moments[0].moment_nm3[1][0],2e-7)
}
