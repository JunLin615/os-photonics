'use strict'

const backside = require('./backside.cjs')
const film = require('./film.cjs')
const tau = 2*Math.PI, c = 299792.458 // nm/ps. Ordinary frequency is in THz.
const positive = x => Number.isFinite(x) && x>0
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const phase = t => [Math.cos(t),Math.sin(t)]
const keys = ['R','T','A','front_A','substrate_A','back_A','balance_error']
const array = (n,f) => Array.from({length:n},(_,i) => f(i))

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

function distribution(spec,count) {
  const {source,shape,lines,center_THz,fwhm_THz} = spec
  check(typeof source==='string' && source.trim(),'Supply a spectrum source')
  if (shape==='lines') {
    check(center_THz===undefined && fwhm_THz===undefined,'Lines use only integrated weights')
    check(Array.isArray(lines) && lines.length>0 && lines.length<=4096 &&
      lines.every(l => l && positive(l.frequency_THz) && positive(l.weight)),
      'Expected 1 to 4096 positive frequencies and integrated weights')
    const total = lines.reduce((s,l) => s+l.weight,0)
    check(positive(total),'Unresolved integrated weight')
    const bins = lines.map(l => ({frequency_THz:l.frequency_THz,weight:l.weight/total}))
    const center = bins.reduce((s,l) => s+l.frequency_THz*l.weight,0)
    function moment(delay) {
      let re = 0, im = 0
      for (const {frequency_THz:f,weight} of bins) {
        const t = tau*(f-center)*delay
        re += weight*Math.cos(t)
        im += weight*Math.sin(t)
      }
      return [re,im]
    }
    return {center,bins,moment}
  }
  check(lines===undefined && ['gaussian','uniform'].includes(shape) && positive(center_THz) && positive(fwhm_THz),
    'Specify gaussian or uniform frequency density with center_THz and fwhm_THz')
  const gaussian = shape==='gaussian'
  const sigma = fwhm_THz/Math.sqrt(8*Math.log(2))
  const half = gaussian ? 8*sigma : fwhm_THz/2
  check(positive(center_THz-half) && center_THz+half/count>center_THz,
    'Require resolved positive frequency range')
  function grid(size) {
    const samples = array(size,j => {
      const x = half*(2*(j+0.5)/size-1)
      return {frequency_THz:center_THz+x,weight:gaussian ? Math.exp(-0.5*(x/sigma)**2) : 1}
    })
    const total = samples.reduce((s,l) => s+l.weight,0)
    return samples.map(l => ({...l,weight:l.weight/total}))
  }
  function moment(delay) {
    const a = Math.PI*fwhm_THz*delay
    return [gaussian ? Math.exp(-0.5*(tau*sigma*delay)**2) : a===0 ? 1 : Math.sin(a)/a,0]
  }
  return {center:center_THz,bins:grid(count),coarse:grid(count/2),moment}
}

// Freeze coating amplitudes, substrate index and attenuation at the
// supplied center. Expand the exact Airy power as a cosine series.
function frozen(stack,spectrum,terms) {
  const wavelength_nm = c/spectrum.center
  const central = {...stack,wavelength_nm}
  const state = backside({...central,coherence:0})
  const front = film(central)
  const n0 = front.indices[0][0], ns = front.indices.at(-1)[0]
  const {substrate_thickness_nm:d,polarization,layers=[],back_layers=[],exit_n=1} = stack
  const inward = {wavelength_nm,polarization,angle_deg:state.substrate_angle_deg,incident_n:ns}
  const reverse = film({...inward,substrate_n:n0,layers:[...layers].reverse()})
  const rear = film({...inward,substrate_n:exit_n,layers:back_layers})
  const delay_ps = 2*d*ns*Math.cos(inward.angle_deg*Math.PI/180)/c
  check(spectrum.center*delay_ps<1e9,'Unresolved substrate phase scale')
  const carrier = phase(tau*spectrum.center*delay_ps)
  const feedback = mul(mul(reverse.r,rear.r),carrier).map(v => v*state.single_pass_power)
  const radius = Math.hypot(...feedback)
  check(radius<1,'Unresolved return series')
  let g = [1,0], T = state.T
  const moments = array(terms,i => {
    g = mul(g,feedback)
    const gamma = spectrum.moment((i+1)*delay_ps)
    const delta_T = 2*state.T*mul(g,gamma)[0]
    T += delta_T
    return {lag:i+1,gamma,delta_T}
  })
  const tail_bound = 2*state.T*radius**(terms+1)/(1-radius)
  return {delay_ps,fsr_THz:1/delay_ps,uniform_phase_T:state.T,
    feedback,moments,T,tail_bound}
}

module.exports = function etalon({stack,spectrum,samples=128,terms=16,scan_nm,
  tolerance=1e-6}) {
  check(stack && spectrum && stack.coherence===undefined && stack.wavelength_nm===undefined &&
    positive(stack.substrate_thickness_nm),'Provide a finite stack without coherence or wavelength')
  check(Number.isInteger(samples) && samples>=8 && samples<=4096 && samples%2===0 &&
    Number.isInteger(terms) && terms>=1 && terms<=256 && positive(tolerance),
    'Expected even samples 8..4096, terms 1..256 and positive tolerance')
  const spec = distribution(spectrum,samples)
  const depths = scan_nm===undefined ? [stack.substrate_thickness_nm] : scan_nm
  check(Array.isArray(depths) && depths.length>0 && depths.every(positive) &&
    depths.length<=512 && spec.bins.length*depths.length<=65536 &&
    spec.bins.length*depths.length*terms<=2000000,'Invalid or excessive thickness scan')
  function average(plate,bins) {
    const out = Object.fromEntries(keys.map(k => [k,0]))
    for (const {frequency_THz,weight} of bins) {
      const result = backside({...plate,coherence:1,wavelength_nm:c/frequency_THz})
      for (const k of keys) out[k] += weight*result[k]
    }
    return out
  }
  const rows = depths.map(substrate_thickness_nm => {
    const plate = {...stack,substrate_thickness_nm}
    const fine = average(plate,spec.bins)
    const coarse = spec.coarse ? average(plate,spec.coarse) : null
    const changes = coarse && Object.fromEntries(keys.map(k => [k,Math.abs(fine[k]-coarse[k])]))
    const reference = frozen(plate,spec,terms)
    const difference_T = fine.T-reference.T
    const warnings = []
    if (changes && Math.max(...Object.values(changes))>tolerance) warnings.push('frequency_grid')
    if (reference.tail_bound>tolerance) warnings.push('return_tail')
    if (Math.abs(difference_T)>tolerance+reference.tail_bound) warnings.push('frozen_disagreement')
    if (Math.abs(fine.balance_error)>tolerance) warnings.push('balance')
    check([difference_T,reference.delay_ps,reference.fsr_THz,...Object.values(fine)]
      .every(Number.isFinite),'Nonfinite integrated response')
    return {substrate_thickness_nm,...fine,changes,frozen:reference,difference_T,warnings}
  })
  const min = Math.min(...rows.map(r => r.T)), max = Math.max(...rows.map(r => r.T))
  const sampled_visibility = new Set(depths).size>1 && max+min>0 ? (max-min)/(max+min) : null
  return {source:spectrum.source,shape:spectrum.shape,center_THz:spec.center,
    bins:spec.bins,terms,tolerance,rows,sampled_visibility}
}
