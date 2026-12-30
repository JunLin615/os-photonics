'use strict'
const receive=require('../os_photonics/cubereceiver.cjs')
const ex={"task":"cubereceiver","device":{"task":"cubewave","wavelength_nm":532,"pitch_nm":40,"cells":[{"ijk":[0,0,0],"n":1.5}]},"axis":[0,0,1],"x_axis":[1,0,0],"distance_m":0.001,"size_m":[0.0006,0.0004],"irradiance_W_m2":1000,"reference_W":1e-12}
function check(x,label) { if(!x) throw Error(label) }
function near(x,y,t) { check(Math.abs(x-y)<t, [x,y,t].join(' ')) }
const a=receive(ex)
check(a.status==='computed'&&a.mode_W<a.selected_W&&a.selected_W<a.collected_W,'mode power')
near(a.plus_W-a.minus_W,a.beat_W,1e-27)
near(a.plus_W+a.minus_W,ex.reference_W+a.selected_W,1e-27)
near(a.solid_angle_sr,4*Math.atan(.3*.2/Math.sqrt(1+.3**2+.2**2)),1e-13)
// Shift the plane by half a wavelength, retaining exactly the same angle.
const D=ex.distance_m+ex.device.wavelength_nm*.5e-9
const b=receive({...ex,distance_m:D,size_m:ex.size_m.map(x=>x*D/ex.distance_m)})
near(b.beat_W/a.beat_W,-1,1e-10)
near(b.collected_W/a.collected_W,1,1e-12)
const q=receive({...ex,reference_phase_rad:Math.PI/2})
near(q.beat_W,2*Math.sqrt(ex.reference_W)*a.mode_sqrt_W[1],1e-27)
// Exact azimuthal symmetry of the square under a quarter-turn.
const circular={...ex,device:{...ex.device,polarization:[1,[0,1],0]},size_m:[.0004,.0004]}
const h=Math.SQRT1_2
const same=receive({...circular,analyzer:[[h,0],[0,h]]})
const opposite=receive({...circular,analyzer:[[h,0],[0,-h]]})
near(same.selected_W+opposite.selected_W,same.collected_W,1e-29)
near(opposite.mode_W/same.mode_W,0,1e-24)
check(opposite.selected_W>0,'orthogonal local light')
// Six gnomonic square projections tile the entire sphere. Compare to
// independent optical work minus absorption on the two full cubes.
let total=0,omega=0
const device={"task":"cubewave","wavelength_nm":532,"pitch_nm":40,"cells":[{"ijk":[0,0,0],"n":[1.8,0.02]},{"ijk":[1,0,0],"n":[1.8,0.02]}]}
for(let j=0;j<3;j++) for(const sign of [1,-1]) {
  const axis=[0,1,2].map(i=>i===j?sign:0)
  const x_axis=[0,1,2].map(i=>Number(i===(j+1)%3))
  const r=receive({...ex,device,axis,x_axis,size_m:[.002,.002],nodes:12})
  check(r.status==='computed','cube face')
  total+=r.cross_section_nm2
  omega+=r.solid_angle_sr
}
const source=require('../os_photonics/cubewave.cjs')(device)
near(total,source.extinction_nm2-source.absorption_nm2,1e-9)
near(omega,4*Math.PI,1e-12)
const flat=receive({...ex,wavefront:'plane'})
check(flat.status==='unresolved'&&flat.diagnostics.undersampled,'plane alias')
const small=receive({...ex,wavefront:'plane',size_m:[1e-5,1e-5]})
check(small.status==='computed'&&small.mode_W<small.selected_W,'plane fringes')
check(receive({...ex,distance_m:1e-6}).status==='unresolved','far zone')
check(receive({...ex,device:{...device,nodes:2}}).status==='source_unresolved','source')
const dark=receive({...ex,device:{...device,cells:[{ijk:[0,0,0],n:1}]}})
near(dark.plus_W,ex.reference_W/2,1e-30)
near(dark.beat_W,0,1e-30)

// First Born field is the Fourier transform of the *whole* cube at
// the momentum transfer. Forward amplitude is unattenuated.
const weak={...ex.device,basis:'incident',pitch_nm:120,nodes:3,cells:[{ijk:[0,0,0],n:[1,1e-6]}]}
const k=2*Math.PI/532,t=k*weak.pitch_nm
const forward=(k*k*2e-6*120**3/(4*Math.PI))**2
for(const sign of [1,-1]) {
  const r=receive({...ex,device:weak,axis:[0,0,sign],size_m:[1e-8,1e-8],nodes:3})
  check(r.status==='computed','weak cube')
  near(r.cross_section_nm2/r.solid_angle_sr/forward,sign===1?1:(Math.sin(t)/t)**2,1e-6)
}

// Weak loss. Each forward constant-basis contribution has two sinc
// factors, one from the drive and one from radiation at its own pitch.
const mixed={"task":"cubewave","wavelength_nm":532,"pitch_nm":80,"cells":[{"ijk":[0,0,0],"n":[1,0.000001]},{"ijk":[1,0,0],"n":[1,0.000001]}],"refine_ijk":[[0,0,0]],"nodes":3}
const signal=receive({...ex,device:mixed,size_m:[1e-8,1e-8],nodes:3})
const shape=h=>(Math.sin(k*h/2)/(k*h/2))**2
const amplitude=k*k*80**3*2e-6/(4*Math.PI)*(shape(40)+shape(80))
near(signal.cross_section_nm2/signal.solid_angle_sr/amplitude**2,1,1e-6)

// Compare receiver transpose action with a full forward solve.
const goalInput={"task":"cubereceiver","mode_goal":true,"device":{"task":"cubewave","wavelength_nm":532,"pitch_nm":80,"cells":[{"ijk":[0,0,0],"n":[3,0.1]},{"ijk":[1,0,0],"n":[1.3,0.02]}],"spatial_check":true,"absorption_goal":false},"axis":[0,0.6,0.8],"x_axis":[1,0,0],"distance_m":0.001,"size_m":[0.0006,0.0004],"irradiance_W_m2":1000,"reference_W":1e-12,"analyzer":[[0.6,0],[0,0.8]],"nodes":6,"reference_phase_rad":0.7}
const parent=receive(goalInput)
const child=receive({...goalInput,mode_goal:false,device:{...goalInput.device,
  spatial_check:false,refine_ijk:goalInput.device.cells.map(c=>c.ijk)}})
const goal=parent.mode_goal
check(parent.status==='computed'&&child.status==='computed'&&goal.resolved,'receiver dual')
for(let i=0;i<2;i++) {
  near(goal.change_sqrt_W[i],child.mode_sqrt_W[i]-parent.mode_sqrt_W[i],1e-20)
  near(goal.cells.reduce((s,c)=>s+c.work_sqrt_W[i],0),goal.change_sqrt_W[i],1e-21)
}
near(goal.mode_change_W,child.mode_W-parent.mode_W,1e-26)
near(goal.beat_change_W,child.beat_W-parent.beat_W,1e-26)
check(goal.lift_error_sqrt_W<1e-20,'nested phase')

// Tilted carrier with heterogeneous octants and nontrivial reference phase.
const indices=Array.from({length:8},(_,i)=>[1.5+i/20,.02])
const phased={...ex.device,basis:'incident',nodes:2,rtol:.01,
  direction:[.6,0,.8],polarization:[.8,0,-.6],refine_ijk:[[0,0,0]],
  cells:[{ijk:[0,0,0],n_octants:indices}]}
const rect={...goalInput,mode_goal:false,device:phased}
const local=receive(rect)
const direct=receive({...rect,device:{...phased,refine_ijk:[],pitch_nm:20,
  origin_nm:[-10,-10,-10],cells:indices.map((n,i)=>({ijk:[i>>2,i>>1&1,i&1],n}))}})
check(local.status==='computed'&&direct.status==='computed','carrier receiver')
near(local.collected_W,direct.collected_W,1e-26)
near(local.beat_W,direct.beat_W,1e-26)
for(let i=0;i<2;i++) near(local.mode_sqrt_W[i],direct.mode_sqrt_W[i],1e-20)

// Matched reference. The leading unmatched power for a narrow square
// follows from the dipole pattern, cube factor and planar Jacobian.
const tiny={...ex,distance_m:.1,size_m:[20e-6,20e-6],nodes:4,reference_W:0}
const base=receive(tiny)
const angle=Math.atan2(base.mode_sqrt_W[1],base.mode_sqrt_W[0])
const match={...tiny,reference_W:base.mode_W,reference_phase_rad:angle}
const nulled=receive({...match,reference_phase_halfwidth_rad:1e-8})
const halfAngle=tiny.size_m[0]/(2*tiny.distance_m)
const v=k*ex.device.pitch_nm/2
const B=(1-v/Math.tan(v))/2-v*v/6
const variance=4*halfAngle**4/45*((B-1.25)**2+(B-.75)**2)
near(nulled.unmatched_W/base.mode_W/variance,1,1e-5)
near(nulled.minus_W/(base.mode_W*variance/2),1,1e-5)
near((nulled.phase_interval.minus_W[1]-nulled.minus_W)/(base.mode_W*5e-17),1,1e-5)
const shifted=receive({...match,reference_phase_rad:angle+1e-8})
near((shifted.minus_W-nulled.minus_W)/(base.mode_W*5e-17),1,1e-5)
const full=receive({...match,reference_phase_halfwidth_rad:Math.PI})
for(const interval of [full.phase_interval.plus_W,full.phase_interval.minus_W]) {
  near(interval[0]/nulled.minus_W,1,1e-5)
  near(interval[1]/nulled.plus_W,1,1e-12)
}
near(opposite.unmatched_W/opposite.selected_W,1,1e-12)
check(nulled.diagnostics.delta_minus_W<nulled.minus_W*1e-5,'null quadrature')
let rejected=false
try {receive({...tiny,reference_phase_halfwidth_rad:-1})} catch(e) {rejected=e instanceof RangeError}
check(rejected,'negative phase uncertainty')
