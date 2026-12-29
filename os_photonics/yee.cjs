'use strict'

const pi = Math.PI
const abs2 = ([x,y]) => x*x+y*y
const distance = (a,b) => Math.hypot(a[0]-b[0],a[1]-b[1])
const positive = x => Number.isFinite(x) && x>0

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

function ratio([x,y],[a,b],phase) {
  const f = 1/(a*a+b*b)
  const r = (x*a+y*b)*f, i = (y*a-x*b)*f
  return [r*Math.cos(phase)+i*Math.sin(phase),i*Math.cos(phase)-r*Math.sin(phase)]
}

function change(a,b) {
  return {r:distance(a.r,b.r),t:distance(a.t,b.t),R:Math.abs(a.R-b.R),T:Math.abs(a.T-b.T)}
}

function grid(model,h) {
  const {wavelength_nm:w,incident_n:n0,substrate_n:ns,layers,cycles,courant} = model
  const cells = layers.map(({thickness_nm:d}) => {
    const count = Math.round(d/h)
    check(count>=1 && Math.abs(count*h-d)<=1e-10*d,'spacing_nm must divide every layer thickness')
    return count
  })
  const depth = cells.reduce((a,b) => a+b,0)
  const indices = [n0,ns,...layers.map(l => l.n)]
  const min = Math.min(...indices), max = Math.max(...indices)
  const S = courant*min // c dt / h
  const dt = S*h/w // in vacuum optical periods
  const steps = Math.ceil(cycles/dt)
  check(w/(max*h)>=8 && dt<=1/8,'Resolve shortest wavelength and period with >=8 samples')
  check(Number.isFinite(steps) && steps<=4000 && depth<=2048,'Yee grid exceeds step or cell budget')

  // E_i lies at (i-first+1/2)h with both interfaces on H faces.
  // Padding enforces causality even at the maximum stencil speed.
  const pad = Math.ceil(steps/2)+2
  const src = pad, left = src+4, first = src+9, right = first+depth+4
  const end = right+pad
  const echo = Math.min(src+left,2*end-src-right)
  check(echo>steps,'Boundary can reach the monitors')
  const work = 2*end*steps
  check(work<=34000000,'Yee grid exceeds cell update budget')
  const E = new Float64Array(end+1), H = new Float64Array(end)
  const coef = new Float64Array(end+1)
  const ref = new Float64Array(steps)
  const incident = [0,0], reflected = [0,0], transmitted = [0,0]
  const wave = n => 2*Math.asin(n/S*Math.sin(pi*dt)) // radians per cell
  const referenceDistance = 4.5
  function spectrum() {
    check(abs2(incident)>1e-16,'Insufficient incident spectral power')
    const r = ratio(reflected,incident,2*referenceDistance*wave(n0))
    const t = ratio(transmitted,incident,referenceDistance*(wave(n0)+wave(ns)))
    const R = abs2(r), T = abs2(t)*ns/n0
    check(Number.isFinite(R+T),'Nonfinite Yee fields')
    // Yee face flux uses a spatial average of E at the staggered H face.
    const discrete_T = T*Math.cos(wave(ns)/2)/Math.cos(wave(n0)/2)
    return {r,t,R,T,balance_error:1-R-T,discrete_T,discrete_balance_error:1-R-discrete_T}
  }
  let short, peak = 0, tail = 0
  const cut = Math.floor(0.8*steps)
  for (let pass=0; pass<2; pass++) {
    E.fill(0)
    H.fill(0)
    coef.fill(S/n0**2)
    if (pass) {
      let i = first
      layers.forEach(({n},l) => {
        coef.fill(S/n**2,i,i+cells[l])
        i += cells[l]
      })
      coef.fill(S/ns**2,i)
    }
    for (let j=0; j<steps; j++) {
      for (let i=0; i<end; i++) H[i] += S*(E[i]-E[i+1])
      for (let i=1; i<end; i++) E[i] += coef[i]*(H[i-1]-H[i])
      const time = (j+1)*dt, phase = 2*pi*time
      E[src] += Math.exp(-0.5*((time-5)/0.7)**2)*Math.cos(phase)
      if (!pass) {
        ref[j] = E[left]
        continue
      }
      const back = E[left]-ref[j], out = E[right]
      const amplitude = Math.max(Math.abs(back),Math.abs(out),Math.abs(ref[j]))
      peak = Math.max(peak,amplitude)
      if (j>=cut) tail = Math.max(tail,amplitude)
      for (let part=0; part<2; part++) {
        const weight = part===0 ? Math.cos(phase) : Math.sin(phase)
        incident[part] += weight*ref[j]
        reflected[part] += weight*back
        transmitted[part] += weight*out
      }
      if (j+1===cut) short = spectrum()
    }
  }
  const full = spectrum()
  return {...full,spacing_nm:h,steps,dt_fs:S*h/299.792458,layer_cells:cells,
    electric_nodes:end+1,cell_updates:work,earliest_boundary_step:echo,
    monitor_z_nm:[-referenceDistance*h,(depth+referenceDistance)*h],
    incident_dft:incident,short_steps:cut,window_change:change(full,short),
    tail_relative:tail/peak}
}

module.exports = function yee({wavelength_nm,spacing_nm,incident_n=1,substrate_n=1,
  layers=[],cycles=16,courant=0.9,tolerance=0.01,angle_deg=0,polarization='s'}) {
  check(angle_deg===0 && ['s','p'].includes(polarization),'Normal incidence only')
  check([wavelength_nm,spacing_nm,incident_n,substrate_n,tolerance].every(positive),
    'Expected positive lengths, real indices and tolerance')
  check(Array.isArray(layers) && layers.length<=128 &&
    layers.every(l => l && positive(l.n) && positive(l.thickness_nm)),
    'Expected up to 128 lossless nondispersive layers')
  check(Number.isFinite(cycles) && cycles>=12 && cycles<=128 && positive(courant) && courant<=1,
    'Require 12 to 128 cycles and 0 < courant <= 1')
  const model = {wavelength_nm,incident_n,substrate_n,layers,cycles,courant}
  const coarse = grid(model,spacing_nm)
  const fine = grid(model,spacing_nm/2)
  const grid_change = change(coarse,fine)
  const reasons = []
  const transit = layers.reduce((sum,l) => sum+l.n*l.thickness_nm/wavelength_nm,0)
  if (5+transit+4*0.7>0.8*cycles) reasons.push('short_transit_window')
  if (Object.values(grid_change).some(x => x>tolerance)) reasons.push('grid')
  for (const [name,g] of [['coarse',coarse],['fine',fine]]) {
    if (Object.values(g.window_change).some(x => x>tolerance) ||
        g.tail_relative>tolerance) reasons.push(name+'_window')
    if (Math.abs(g.balance_error)>tolerance) reasons.push(name+'_balance')
  }
  return {...fine,coarse,transit_cycles:transit,grid_change,tolerance,reasons,
    status:reasons.length ? 'unresolved' : 'within_limits'}
}
