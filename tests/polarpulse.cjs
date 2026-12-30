'use strict'

const solve = require('../os_photonics/polarpulse.cjs')
const scalar = require('../os_photonics/pulse.cjs')
const pmd = require('../os_photonics/pmd.cjs')
const c = 299.792458
const tau = 2*Math.PI
const layer = {axis_deg:0,n_u:1,n_v:1.5,thickness_nm:600}
const base = {solver:'anisotropic',stack:{substrate_n:1,layers:[layer]},
  omega0_rad_fs:tau*c/600,domega_rad_fs:0.001,
  amplitudes:Array.from({length:81},(_,j) => {
    const a = 1e-8*Math.exp(-((j-40)**2)/72)
    return [[a,0],[a,0]]
  })}

function near(x,y,tol) {
  if (!(Math.abs(x-y)<=tol)) throw new Error('Got '+x+', expected '+y)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected pulse diagnostics')
}

const gaussian = solve(base)
const [x,y] = gaussian.transmitted.centroid_fs
const local = pmd({...base.stack,solver:base.solver,wavelength_nm:600,side:'T'})
near(y-x,local.dgd_fs,1e-4)
check(!gaussian.warnings.length)
for (const channel of ['incident','reflected','transmitted']) {
  near(gaussian[channel].parseval_error_J_m,0,1e-27)
}

// Flat spectrum produces a discrete impulse. The y component has
// transmission 0.96 at 12 fs and an echo multiplied by 0.04 at 36 fs.
const split = solve({...base,omega0_rad_fs:tau,domega_rad_fs:tau/256,
  stack:{layers:[{...layer,thickness_nm:8*c}]},
  amplitudes:Array.from({length:256},() => [[1e-8,0],[0,-1e-8]])})
const peak = split.incident.envelope[128][0][0]
const field = split.transmitted.envelope
near(field[136][0][0]/peak,1,1e-12)
near(field[140][1][1]/peak,-0.96,1e-12)
near(field[164][1][1]/peak,-0.96*0.04,1e-12)
near(split.incident.stokes_W_m[128][3]/peak**2,2,1e-12)
near(split.transmitted.stokes_W_m[136][1]/peak**2,1,1e-12)
near(split.transmitted.stokes_W_m[140][1]/peak**2,-(0.96**2),1e-12)
near(split.absorbed_J_m/split.incident.energy_J_m,0,1e-12)
check(split.warnings.includes('incident_spectral_edge'))

// Compare both scalar limits, including oblique p admittance and
// asymmetric lossy material. Reflection uses fixed tangential signs.
const spec = {source:'synthetic',samples:[[500,1.4,0.04],[700,1.6,0.02]]}
const layers = [{n:spec,thickness_nm:140},{n:1.7,thickness_nm:90}]
const stack = {angle_deg:25,incident_n:1.1,substrate_n:1.3,
  layers:layers.map(l => ({axis:[1,1,0],n_o:l.n,n_e:l.n,thickness_nm:l.thickness_nm}))}
const lossy = solve({...base,solver:'oblique',stack})
let total = 0
for (const [i,polarization] of ['p','s'].entries()) {
  const ref = scalar({...base,stack:{...stack,layers,polarization},
    amplitudes:base.amplitudes.map(bin => bin[i])})
  total += ref.absorbed_J_m
  for (const channel of ['reflected','transmitted']) {
    ref[channel].envelope.forEach(([re,im],j) => {
      near(lossy[channel].envelope[j][i][0],re,1e-10)
      near(lossy[channel].envelope[j][i][1],im,1e-10)
    })
  }
}
near(lossy.layer_J_m[0],total,1e-27)
near(lossy.layer_J_m[1],0,1e-27)
near(lossy.balance_error_J_m,0,1e-27)
check(lossy.layer_J_m[0]>0)

// One complete time-window shift aliases to zero. An off-grid probe
// sees a different phase even when adjacent frequency samples agree.
const wrapped = solve({...base,stack:{layers:[{...layer,n_v:1,
  thickness_nm:tau*c/base.domega_rad_fs}]}})
check(wrapped.warnings.includes('t_frequency_step'))
for (const bad of [{domega_rad_fs:1},{amplitudes:[[[1,2]]]},
  {solver:'oblique',stack:{incident_n:1.6,substrate_n:1,angle_deg:50}}]) {
  let rejected = false
  try { solve({...base,...bad}) } catch (e) { rejected = true }
  check(rejected)
}

// Rotate the optic axes and incident vector together. The split output
// transforms as a vector. Complex superposition retains all phases.
const rotated = solve({...base,stack:{layers:[{...layer,axis_deg:45}]},
  amplitudes:base.amplitudes.map(([a]) => [[0,0],[Math.SQRT2*a[0],0]])})
gaussian.transmitted.envelope.forEach(([u,v],j) => {
  for (let k=0; k<2; k++) {
    near(rotated.transmitted.envelope[j][0][k],(u[k]-v[k])*Math.SQRT1_2,1e-12)
    near(rotated.transmitted.envelope[j][1][k],(u[k]+v[k])*Math.SQRT1_2,1e-12)
  }
})
const shifted = solve({...base,amplitudes:base.amplitudes.map(([a],j) =>
  [a,a].map(([r]) => [j%2 ? -r : r,0]))})
check(shifted.warnings.includes('incident_time_edge'))
{

// At an integer half-wave resonance in air, phase delay derivative is
// (1+n^2)d/(2c). The two circular eigenvectors remain uncoupled.
const biased={bias_axis:[0,0,1],n_plus:1.5,n_minus:1,n_parallel:1,thickness_nm:600}
const mixed={solver:'oblique',substrate_n:1,layers:[biased],wavelength_nm:600,side:'T'}
const resonant=pmd(mixed)
near(resonant.dgd_fs,.625*600/c,2e-6)
for(const s of [-1,1]){
  const response=solve({...base,solver:'oblique',stack:{substrate_n:1,layers:[biased]},
    amplitudes:base.amplitudes.map(([[a]])=>[[a,0],[0,s*a]])})
  const target=(s===1?1.625:1)*600/c
  for(const gd of response.transmitted.centroid_fs)near(gd,target,2e-4)
  near(resonant.delay_extrema_fs[s===1?1:0],target,2e-6)
}
const principal={principal_axes:[[1,0,0],[0,1,0],[0,0,1]],
  principal_n:[1,1.5,1.2],thickness_nm:600}
const pair=pmd({...mixed,layers:[biased,principal]})
check(pair.index_keys===null&&pair.layer_index_keys[1][2]==='principal_n[2]')
const spec={source:'synthetic',samples:[[500,1.6,0],[600,1.5,0],[700,1.48,0]]}
const knot=pmd({...mixed,layers:[biased,{...principal,principal_n:[1,spec,1]}]})
check(knot.status==='material_knot'&&knot.sources[6]==='synthetic')

}

{
  const oriented={"thickness_nm":200,"oriented_lorentz":{"source":"synthetic two directions","epsilon_inf":2.25,"valid_nm":[500,620],"terms":[{"axis":[1,1,0],"term":[0.08,550,0.1]},{"axis":[1,-1,0],"term":[0.02,550,0.1]}]}}
  const law=oriented.oriented_lorentz
  const independent={thickness_nm:200,principal_axes:[[Math.SQRT1_2,Math.SQRT1_2,0],
    [-Math.SQRT1_2,Math.SQRT1_2,0],[0,0,1]],
    principal_n:[...law.terms.map(t=>({source:"synthetic principal",model:"lorentz",
      valid_nm:law.valid_nm,epsilon_inf:law.epsilon_inf,terms:[t.term]})),1.5]}
  const setup={solver:"oblique",side:"T",wavelength_nm:600,substrate_n:1,layers:[oriented]}
  const limits=pmd(setup)
  const principal=pmd({...setup,layers:[independent]})
  check(limits.index_keys[0]==="susceptibility[0]" && limits.sources[2]===law.source)
  for(const sign of [-1,1]){
    const i=sign===1?1:0
    near(limits.delay_extrema_fs[i],principal.delay_extrema_fs[i],1e-8)
    const trace=solve({...base,solver:"oblique",stack:{substrate_n:1,layers:[oriented]},
      domega_rad_fs:.0002,amplitudes:base.amplitudes.map(([[a]])=>[[a,0],[sign*a,0]])})
    for(const gd of trace.transmitted.centroid_fs)near(gd,limits.delay_extrema_fs[i],.0002)
    check(trace.warnings.length===0)
  }
}

{
  const load={"model":"lorentz","source":"synthetic","valid_nm":[500,700],"epsilon_inf":2,"terms":[[0.3,600,0.2]]}
  const run={...base,solver:"oblique",stack:{substrate_n:load,layers:[]},domega_rad_fs:.0002}
  const ret=solve(run)
  check(!ret.warnings.length && ret.transmitted===null && ret.rear_angle_deg===null)
  for(const gd of ret.reflected.centroid_fs)near(gd,1.5730493762762239,2e-5)
  near(ret.substrate_J_m/ret.incident.energy_J_m,1-ret.reflected.energy_J_m/ret.incident.energy_J_m,1e-12)
  const stack={...run.stack,angle_deg:35,layers:[{n_o:[1.6,.012],n_e:[1.95,.02],axis:[1,1,0],thickness_nm:82}]}
  const loaded=solve({...run,stack})
  const thick={n_o:load,n_e:load,axis:[0,0,1],thickness_nm:3500}
  const reference=solve({...run,stack:{...stack,substrate_n:1,layers:[...stack.layers,thick]}})
  check(!loaded.warnings.length && !reference.warnings.length)
  const power=loaded.incident.energy_J_m
  near(loaded.layer_J_m[0]/power,reference.layer_J_m[0]/power,1e-8)
  near(loaded.substrate_J_m/power,reference.layer_J_m[1]/power,1e-8)
  check(loaded.bins.every(b=>b.t===undefined && b.substrate_J_m>=0))
}

{
  const load={"model":"lorentz","source":"synthetic","valid_nm":[400,1000],"epsilon_inf":2,"terms":[[0.3,600,0.2]]}
  const run={...base,solver:"oblique",stack:{substrate_n:load,layers:[]},
    amplitudes:base.amplitudes.map(([[a]])=>[[a,0],[0,0]]),
    domega_rad_fs:.025,substrate_edges_nm:[0,50,150,300]}
  const ret=solve(run)
  const thick=[50,100,150,3200].map(thickness_nm=>
    ({axis:[0,0,1],n_o:load,n_e:load,thickness_nm}))
  const ref=solve({...run,substrate_edges_nm:undefined,stack:{substrate_n:1,layers:thick}})
  const depth=ret.substrate_depth,total=ret.substrate_J_m
  check(!ret.warnings.length && !ref.warnings.length)
  near(depth.closure_J_m/total,0,1e-12)
  near(depth.tail_J_m/total,.05957902464657,1e-10)
  near(Math.exp(-300*ret.bins[40].decay_per_nm),Math.exp(-Math.PI),1e-12)
  ;[...depth.slices_J_m,depth.tail_J_m].forEach((v,i)=>near(v/total,ref.layer_J_m[i]/total,1e-8))
}

{
  const load={"model":"lorentz","source":"synthetic","valid_nm":[400,1000],"epsilon_inf":2,"terms":[[0.3,600,0.2]]}
  const run={...base,solver:"oblique",stack:{substrate_n:load,layers:[]},
    amplitudes:[[[0,0],[0,0]],[[1,0],[0,0]],[[0,1],[0,0]]],
    domega_rad_fs:.15,substrate_edges_nm:[0,170]}
  const T=tau/run.domega_rad_fs
  const result=solve({...run,substrate_gates_fs:[[-T/2,-T/7],[-T/7,T/2]]})
  const {slices_J_m,tail_J_m,gates}=result.substrate_depth
  near(gates[0].slices_J_m[0]+gates[1].slices_J_m[0],slices_J_m[0],1e-13)
  near(gates[0].tail_J_m+gates[1].tail_J_m,tail_J_m,1e-13)
  // Independent midpoint integration from continuity of tangential
  // E at the bare interface. Sum oscillator velocities before squaring.
  const modes=result.bins.slice(1).map(({r,omega_rad_fs:w,substrate_n:[n,k]},j)=>{
    const [x,y]=r[0][0],ratio=w/run.omega0_rad_fs
    const phase=Math.atan2(y,1+x)+j*Math.PI/2+Math.atan2(.2*ratio,1-ratio**2)
    return {phase,beta:w*n/c,alpha:w*k/c,amplitude:Math.hypot(1+x,y)*Math.sqrt(2*w*n*k/c)}
  })
  function quadrature(N){
    let total=0
    for(let i=0;i<N;i++){
      const z=170*(i+.5)/N,[a,b]=modes
      const A=a.amplitude*Math.exp(-a.alpha*z),B=b.amplitude*Math.exp(-b.alpha*z)
      for(let l=0;l<N;l++){
        const t=-T/2+(T/2-T/7)*(l+.5)/N
        const delta=b.phase-a.phase+(b.beta-a.beta)*z-run.domega_rad_fs*t
        total+=A*A+B*B+2*A*B*Math.cos(delta)
      }
    }
    return total*170*(.5-1/7)/(N*N)
  }
  const exact=gates[0].slices_J_m[0]
  near((4*quadrature(128)-quadrature(64))/3,exact,2e-8)
  check(Math.abs(exact-(.5-1/7)*slices_J_m[0])>.01)
}

{
  const load={"model":"lorentz","source":"synthetic","valid_nm":[400,1000],"epsilon_inf":2,"terms":[[0.3,600,0.2]]}
  const half=Math.PI/.025
  const gates=[[-half,0],[0,half]]
  const run={...base,solver:"oblique",stack:{substrate_n:load,layers:[]},
    amplitudes:base.amplitudes.map(([[a]])=>[[a,0],[0,0]]),domega_rad_fs:.025,
    substrate_edges_nm:[0,50,150,300],substrate_gates_fs:gates,gates_fs:gates}
  for(const material of [load,{...load,terms:[...load.terms,[.1,510,.4]]}]){
    const r=solve({...run,stack:{...run.stack,substrate_n:material}})
    const [first,last]=r.substrate_depth.gates
    const energy=r.incident.energy_J_m
    check(first.final_J_m>.1*energy && first.status==="integrated")
    near(first.final_J_m/energy,last.initial_J_m/energy,1e-12)
    near((first.dissipated_J_m+last.dissipated_J_m)/energy,r.substrate_J_m/energy,1e-12)
    for(const [i,g] of r.substrate_depth.gates.entries()){
      near(g.closure_J_m/energy,0,1e-12)
      near(g.entered_J_m/energy,(r.incident.gates[i].energy_J_m-r.reflected.gates[i].energy_J_m)/energy,1e-12)
    }
  }
}

{
  const load={"model":"lorentz","source":"synthetic","valid_nm":[400,1000],"epsilon_inf":2,"terms":[[0.3,600,0.2]]}
  const h=Math.PI/.025,windows=[[-h,0],[0,h],[-h,h]]
  const layers=[800,1000].map(thickness_nm=>({axis:[1,0,0],n_o:1,n_e:1,thickness_nm}))
  const run={...base,solver:"oblique",stack:{substrate_n:load,layers},
    amplitudes:base.amplitudes.map(([[a]])=>[[a,0],[0,0]]),domega_rad_fs:.025,
    substrate_edges_nm:[0,50,150,300],substrate_gates_fs:windows,
    gates_fs:windows,layer_gates_fs:windows}
  const r=solve(run),energy=r.incident.energy_J_m
  for(const [i,g] of r.layer_gates.entries()){
    near(g.flux_J_m[0]/energy,(r.incident.gates[i].energy_J_m-r.reflected.gates[i].energy_J_m)/energy,1e-11)
    near(g.flux_J_m[2]/energy,r.substrate_depth.gates[i].entered_J_m/energy,1e-11)
  }
  for(const j of [0,1]){
    check(r.layer_gates[0].net_J_m[j]>.1*energy && r.layer_gates[1].net_J_m[j]<-.1*energy)
    near(r.layer_gates[2].net_J_m[j]/energy,0,1e-11)
  }
  const free=solve({...run,stack:{layers,substrate_n:1},substrate_edges_nm:undefined,substrate_gates_fs:undefined})
  for(const [i,g] of free.layer_gates.entries())
    near(g.flux_J_m[2]/energy,free.transmitted.gates[i].energy_J_m/energy,1e-11)
}
