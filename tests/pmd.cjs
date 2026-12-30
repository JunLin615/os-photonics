'use strict'

const pmd = require('../os_photonics/pmd.cjs')
const delay = require('../os_photonics/delay.cjs')
const material = require('../os_photonics/materials.cjs')

function near(a,b,tol) {
  if (!(Math.abs(a-b)<=tol)) throw new Error('Got '+a+', expected '+b)
}
function check(ok) {
  if (!ok) throw new Error('Unexpected delay diagnostics')
}

// Both axes resonant in air. The phase slope includes the etalon
// enhancement (1+n²)/(2n) multiplying the internal flight time.
const layer = {n_u:1,n_v:1.5,axis_deg:27,thickness_nm:600}
const base = {solver:'anisotropic',wavelength_nm:600,substrate_n:1,side:'T',layers:[layer]}
const out = pmd(base)
const flight = 600/299.792458
near(out.delay_extrema_fs[0],flight,1e-6)
near(out.delay_extrema_fs[1],1.625*flight,1e-6)
near(out.dgd_fs,0.625*flight,1e-6)
near(Math.hypot(...out.incident_states[0][0]),Math.cos(27*Math.PI/180),1e-9)
const axis = [Math.cos(27*Math.PI/180),Math.sin(27*Math.PI/180),0]
const rotated = pmd({...base,solver:'oblique',
  layers:[{axis,n_o:1.5,n_e:1,thickness_nm:600}]})
near(rotated.dgd_fs,out.dgd_fs,1e-10)
const dark = pmd({...base,side:'R'})
check(dark.status==='rank_unresolved' && dark.dgd_fs===null)
check(dark.channels[1][1].gd_fs===null)

// Uniform dispersive path. Compare the angular-frequency derivative
// to analytic Sellmeier group index including material dispersion.
const glass = {model:'sellmeier',source:'synthetic',valid_nm:[400,800],terms:[[1.1,10000]]}
const ng = material({material:glass,wavelengths_nm:[600]}).samples[0].group_index
const uniform = pmd({...base,incident_n:glass,substrate_n:glass,
  layers:[{...layer,n_u:glass,n_v:glass}]})
near(uniform.delay_extrema_fs[0],ng*flight,1e-6)
near(uniform.dgd_fs,0,1e-10)
check(uniform.incident_states===null)
const table = {source:'synthetic',samples:[[500,1.6,0],[600,1.5,0],[700,1.48,0]]}
const tabulated = {...base,layers:[{...layer,n_u:table}]}
check(pmd(tabulated).status==='material_knot')
check(pmd({...tabulated,wavelength_nm:630}).status==='sampled')

// Oblique lossy isotropic limit against the separate scalar recursion.
const medium = [1.7,0.03]
const opts = {...base,angle_deg:31,substrate_n:1.3,relative_step:1e-4}
for (const side of ['R','T']) {
  const result = pmd({...opts,side,solver:'oblique',
    layers:[{axis:[1,0,0],n_o:medium,n_e:medium,thickness_nm:250}]})
  check(result.status==='sampled' && result.dgd_fs===null && !result.locally_scalar_gain)
  const reference = ['p','s'].map((polarization,i) => {
    const f = delay({...opts,polarization,layers:[{n:medium,thickness_nm:250}]})
    const key = side==='T' ? 't' : 'r'
    near(result.channels[i][i].gd_fs,f[key].gd_fs,1e-9)
    check(result.channels[i][1-i].status==='undefined_phase')
    return f[key].gd_fs
  }).sort((a,b) => a-b)
  reference.forEach((v,i) => near(result.delay_extrema_fs[i],v,1e-6))
}

// The half steps miss integer phase wraps, the irrational probe resolves them.
const aliased = pmd({...base,layers:[{...layer,n_v:1,thickness_nm:600*20000}]})
check(aliased.status==='large_step' && aliased.dgd_fs===null)
check(pmd({...base,delay_tolerance_fs:1e-10}).status==='step_sensitive')

// Noncommuting layers yield complex Jones states. Differentiate the
// overlap of each propagated state with its own central output.
const twisted = pmd({...base,layers:[layer,{...layer,n_v:[1.55,0.01],axis_deg:63,
  thickness_nm:160}]})
check(twisted.incident_states!==null && twisted.dgd_fs===null)
for (const [i,state] of twisted.incident_states.entries()) {
  function project(sample) {
    return sample.J.map(row => row.reduce(([x,y],[a,b],j) => {
      const [c,d] = state[j]
      return [x+a*c-b*d,y+a*d+b*c]
    },[0,0]))
  }
  const center = project(twisted.samples[2])
  function phase(index) {
    const [re,im] = project(twisted.samples[index]).reduce(([x,y],[a,b],j) => {
      const [c,d] = center[j]
      return [x+a*c+b*d,y+b*c-a*d]
    },[0,0])
    return Math.atan2(im,re)
  }
  near((phase(3)-phase(1))/twisted.step_rad_per_fs,twisted.delay_extrema_fs[i],2e-6)
}

// Synthetic Lorentz resonance. Differentiate log((1-n)/(1+n)) directly.
const lossyCase={"solver":"oblique","wavelength_nm":600,"side":"R","relative_step":0.00001,"substrate_n":{"model":"lorentz","source":"synthetic","valid_nm":[500,700],"epsilon_inf":2,"terms":[[0.3,600,0.2]]}}
const resonantReturn=pmd(lossyCase)
check(resonantReturn.status==="sampled" && resonantReturn.samples.every(v=>v.exit_q2===null))
const exactReturn=40.125/8.125/(2*Math.PI*299.792458/600)
for(const delay of resonantReturn.delay_extrema_fs)near(delay,exactReturn,1e-8)
near(resonantReturn.dgd_fs,0,1e-10)
for(const bad of [{side:"T"},{solver:"anisotropic"},{substrate_n:[1.5,.5]}]){
  let threw=false
  try{pmd({...lossyCase,...bad})}catch(e){threw=true}
  check(threw)
}
