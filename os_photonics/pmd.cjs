'use strict'

const indexAt = require('./materials.cjs').indexAt
const oblique = require('./oblique.cjs')
const anisotropic = require('./anisotropic.cjs')

const add = ([a,b],[c,d]) => [a+c,b+d]
const sub = ([a,b],[c,d]) => [a-c,b-d]
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const scale = ([a,b],s) => [a*s,b*s]
const conj = ([a,b]) => [a,-b]
const norm = z => Math.hypot(...z)
const matrix = f => [0,1].map(i => [0,1].map(j => f(i,j)))
const product = (A,B) => matrix((i,j) => add(mul(A[i][0],B[0][j]),mul(A[i][1],B[1][j])))
const det = A => sub(mul(A[0][0],A[1][1]),mul(A[0][1],A[1][0]))
const inverse = A => {
  const d = det(A)
  return matrix((i,j) => scale(mul(A[1-j][1-i],conj(d)),(i===j ? 1 : -1)/norm(d)**2))
}
const steps = [-1,-0.5,0,0.5,1,Math.SQRT1_2]
const phase = (x,y) => Math.atan2(...mul(conj(x),y).reverse())

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

function gains(J) {
  const sum = Math.hypot(...J.flat(2))**2
  const prod = norm(det(J))**2
  const diff = Math.hypot(norm(J[0][0])**2+norm(J[1][0])**2-
    norm(J[0][1])**2-norm(J[1][1])**2,
    2*norm(add(mul(conj(J[0][0]),J[0][1]),mul(conj(J[1][0]),J[1][1]))))
  const max = (sum+diff)/2
  return {min:max ? prod/max : 0,max,diattenuation:sum ? diff/sum : null}
}

// Output-coordinate form of the delay quotient. For y=Jx,
// Im[y* J' x] / |y|² is the Rayleigh quotient of H below.
function extrema(D,inv) {
  const B = product(D,inv)
  const H = matrix((i,j) => mul([0,-0.5],sub(B[i][j],conj(B[j][i]))))
  const a = H[0][0][0], b = H[1][1][0], off = H[0][1]
  const center = (a+b)/2, radius = Math.hypot((a-b)/2,...off)
  const delays = [center-radius,center+radius]
  function incident(t) {
    const v = Math.abs(t-a)>Math.abs(t-b) ? [off,[t-a,0]] : [[t-b,0],conj(off)]
    const x = inv.map(r => add(mul(r[0],v[0]),mul(r[1],v[1])))
    const length = Math.hypot(...x.flat())
    return length ? x.map(z => scale(z,1/length)) : null
  }
  const gainSlope = Math.hypot(B[0][0][0]-B[1][1][0],...add(B[0][1],conj(B[1][0])))
  return {delays,H,spread:2*radius,states:delays.map(incident),gainSlope}
}

module.exports = function pmd({
  solver,side,wavelength_nm:w,incident_n=1,substrate_n=1,angle_deg=0,layers=[],
  relative_step=1e-4,amplitude_floor=1e-10,delay_tolerance_fs=0.001
}) {
  check(['anisotropic','oblique'].includes(solver) && ['R','T'].includes(side),
    'Choose anisotropic or oblique and side R or T')
  check([w,relative_step,amplitude_floor,delay_tolerance_fs].every(v => Number.isFinite(v) && v>0)
    && relative_step>=1e-9 && relative_step<=0.05 && amplitude_floor<1,
    'Check wavelength, step, amplitude floor and delay tolerance')
  check(Array.isArray(layers) && Number.isFinite(angle_deg) && Math.abs(angle_deg)<90,
    'Expected layers and finite incidence below grazing')
  const omega = 2*Math.PI*299.792458/w, h = relative_step*omega
  check(h>0 && Number.isFinite(h),'Unresolved frequency spacing')
  const wavelengths = steps.map(f => w/(1+f*relative_step))
  const spectrum=require('./crystalindices.cjs')(solver,layers)
  const kernel = solver==='oblique' ? oblique : anisotropic
  const ci = Math.cos(angle_deg*Math.PI/180), si = Math.sin(angle_deg*Math.PI/180)
  const materials = [incident_n,substrate_n,...spectrum.materials.flat()]
  const sources = materials.map(m => m?.source??null)
  const samples = wavelengths.map(wavelength_nm => {
    const [n0,a] = indexAt(incident_n,wavelength_nm)
    const [ns,b] = indexAt(substrate_n,wavelength_nm)
    const loaded = solver==='oblique' && side==='R' && b>0
    check(a===0 && (b===0 || loaded),'Require lossless propagating ports')
    if (loaded) check(typeof substrate_n.source==='string' && substrate_n.source.trim(),
                      'Supply a sourced dispersive absorbing load')
    const values = spectrum.resolve(wavelength_nm)
    const exit = loaded ? [ns,b] : ns
    const model = (loaded ? oblique.direct : kernel)({wavelength_nm,angle_deg,incident_n:n0,
      substrate_n:exit,layers:values,source:substrate_n.source})
    const q2 = ns*ns-(n0*si)**2
    const reflection = side==='R'
    if (!reflection) check(q2>1e-14*ns*ns,'No propagating transmission throughout stencil')
    const cz = reflection ? -ci : Math.sqrt(q2)/ns
    const flux = Math.sqrt((reflection ? n0 : ns)*Math.abs(cz)/(n0*ci))
    const raw = reflection ? model.r : model.t
    const J = matrix((i,j) => scale(raw[i][j],flux*(j ? 1 : ci)/(i ? 1 : cz)))
    return {wavelength_nm,incident_n:n0,substrate_n:exit,
      indices:spectrum.report(values),J,gains:gains(J),exit_q2:loaded ? null : q2}
  })
  const center = samples[2].J
  const result = {solver,side,angle_deg,amplitude_floor,omega_rad_per_fs:omega,step_rad_per_fs:h,sources,
    ...spectrum.layout,samples,jones:center,delay_tolerance_fs,dgd_fs:null}
  const knot = materials.some(spec => spec?.samples?.some(([x]) =>
    x>wavelengths[4] && x<wavelengths[0]))
  if (knot) return {...result,status:'material_knot'}
  if (samples.some(v=>v.exit_q2===null) && samples.some(v=>v.exit_q2!==null))
    return {...result,status:'load_transition'}
  if (samples.some(v => Math.sign(v.exit_q2)!==Math.sign(samples[2].exit_q2))) {
    return {...result,status:'exit_cutoff'}
  }

  // Preserve scalar channel delays where other polarizations are dark.
  result.channels = matrix((i,j) => {
    const z = samples.map(s => s.J[i][j])
    const min = Math.min(...z.map(norm))
    if (min<amplitude_floor) return {status:'undefined_phase',gd_fs:null}
    const [a,b,c,d,e,p] = z
    const increments = [phase(a,b),phase(b,c),phase(c,d),phase(d,e)]
    const probe = phase(c,p)-Math.SQRT1_2*phase(c,e)
    if (Math.max(Math.abs(probe),...increments.map(Math.abs))>=Math.PI/2) {
      return {status:'large_step',gd_fs:null}
    }
    const coarse = (phase(a,c)+phase(c,e))/(2*h), fine = (phase(b,c)+phase(c,d))/h
    const change_fs = Math.abs(coarse-fine)
    return {status:change_fs<=delay_tolerance_fs ? 'sampled' : 'step_sensitive',
      gd_fs:fine,change_fs}
  })
  const low = Math.min(...samples.map(s => s.gains.min))
  const high = Math.max(...samples.map(s => s.gains.max))
  if (!(low>0) || low<amplitude_floor**2 || low<high*1e-16) return {...result,status:'rank_unresolved'}
  const inv = inverse(center)
  const relative = samples.map(s => product(matrix((i,j) => sub(s.J[i][j],center[i][j])),inv))
  const excursion = Math.max(...relative.map(M => Math.hypot(...M.flat(2))))
  result.excursion = excursion
  if (excursion>=0.5) return {...result,status:'large_step'}
  const difference = (a,b) => matrix((i,j) =>
    scale(sub(samples[b].J[i][j],samples[a].J[i][j]),1/((steps[b]-steps[a])*h)))
  const coarse = extrema(difference(0,4),inv), fine = extrema(difference(1,3),inv)
  const change_fs = Math.hypot(...matrix((i,j) => sub(coarse.H[i][j],fine.H[i][j])).flat(2))
  check([change_fs,...fine.delays].every(Number.isFinite),'Nonfinite polarization delay')
  const resolved = change_fs<=delay_tolerance_fs
  const isotropicGain = samples[2].gains.diattenuation<=1e-9 &&
    fine.gainSlope<=delay_tolerance_fs
  const distinct = fine.spread>Math.max(2*change_fs,1e-10)
  return {...result,status:resolved ? 'sampled' : 'step_sensitive',
    output_delay_matrix_fs:fine.H,delay_extrema_fs:fine.delays,
    incident_states:resolved && distinct ? fine.states : null,
    conditional_spread_fs:fine.spread,change_fs,differential_gain_slope_fs:fine.gainSlope,
    locally_scalar_gain:isotropicGain,
    dgd_fs:resolved && isotropicGain ? fine.spread : null}
}
