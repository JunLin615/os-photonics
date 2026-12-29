'use strict'

const filmports = require('./filmports.cjs')
const ports = require('./ports.cjs')
const schema = 'os-photonics/coherent-film/1'
const positive = v => Number.isFinite(v) && v>0
const named = v => typeof v==='string' && v.trim()
function check(ok,msg) { if (!ok) throw new RangeError(msg) }
function ordered(values) {
  check(Array.isArray(values) && values.length>=2 &&
    values.every((w,i)=>positive(w) && (!i || w>values[i-1])), 'expected increasing vacuum wavelengths')
}

function mix(a,b,f) {
  return a.map((row,i)=>row.map((z,j)=>z.map((x,k)=>x*(1-f)+b[i][j][k]*f)))
}

// Piecewise convex combinations preserve reciprocity and contractivity.
// They can introduce apparent loss even when both nodes are unitary.
function evaluate(table,wavelength_nm,incident) {
  const {source,basis,rows,angle_deg,polarization,reference_planes_nm} = table
  check(table.schema===schema && table.kind==='calculated' && named(source) &&
    ['p','s'].includes(polarization) && basis==='tangential-'+polarization &&
    Number.isFinite(angle_deg) && Math.abs(angle_deg)<90 &&
    Array.isArray(reference_planes_nm) && reference_planes_nm.length===2 &&
    reference_planes_nm.every(Number.isFinite) && Array.isArray(rows) && positive(wavelength_nm),
    'expected calculated coherent film table and positive wavelength')
  ordered(rows.map(r=>r.wavelength_nm))
  const i = rows.findIndex(r=>r.wavelength_nm>=wavelength_nm)
  const info = {source,basis,angle_deg,polarization,reference_planes_nm,wavelength_nm}
  if (i<0 || wavelength_nm<rows[0].wavelength_nm) return {...info,status:'outside'}
  const b = rows[i], a = rows[i-1], exact = b.wavelength_nm===wavelength_nm
  if (!exact && a.interval?.status!=='sampled') return {...info,status:'unresolved'}
  const S = exact ? b.S : mix(a.S,b.S,(wavelength_nm-a.wavelength_nm)/(b.wavelength_nm-a.wavelength_nm))
  const r = ports({sections:[{S,source}],incident,basis,wavelength_nm})
  check(r.passive && r.reciprocal,'inconsistent passive reciprocal film data')
  return {...info,status:exact?'exact_node':'interpolated',S,incident:r.incident,
    outgoing:r.outgoing,incident_W_m:r.incident_W_m,outgoing_W_m:r.outgoing_W_m,
    missing_W_m:r.missing_W_m,unitarity_error:r.unitarity_error,
    interval:exact ? null : a.interval}
}

module.exports = function spectralports({table,wavelength_nm,incident,source,stack,angle_deg,
                                        polarization,wavelengths_nm,atol,max_step_nm,max_depth}) {
  if (table!==undefined) {
    check([source,stack,angle_deg,polarization,wavelengths_nm,atol,max_step_nm,max_depth]
      .every(v=>v===undefined),'use the stored channel and reference planes')
    return evaluate(table,wavelength_nm,incident)
  }
  check(named(source) && stack && !('incident' in stack) && incident===undefined &&
    wavelength_nm===undefined && Number.isFinite(angle_deg) && Math.abs(angle_deg)<90 &&
    ['s','p'].includes(polarization) && positive(atol) && positive(max_step_nm) &&
    Number.isSafeInteger(max_depth) && max_depth>=0,'invalid film channel or refinement settings')
  ordered(wavelengths_nm)
  const cache = new Map(), rows = []
  let reference_planes_nm
  function sample(wavelength_nm) {
    if (!cache.has(wavelength_nm)) {
      const r = filmports({...stack,wavelength_nm,angle_deg,polarization})
      check(r.passive && r.reciprocal,'unresolved passive film')
      reference_planes_nm = r.reference_planes_nm
      cache.set(wavelength_nm,{wavelength_nm,S:r.S})
    }
    return cache.get(wavelength_nm)
  }
  function interval(a,b,depth) {
    const width = b.wavelength_nm-a.wavelength_nm
    const probes = [0.25,0.5,0.75].map(f=>{
      const w = a.wavelength_nm+f*width
      check(w>a.wavelength_nm && w<b.wavelength_nm,'unresolved wavelength increment')
      const S = sample(w).S.flat(2)
      const error = Math.hypot(...mix(a.S,b.S,f).flat(2).map((v,i)=>v-S[i]))
      return {wavelength_nm:w,error}
    })
    const max_error = Math.max(...probes.map(p=>p.error))
    const failed = max_error>atol || width>max_step_nm
    if (failed && depth<max_depth) {
      const m = sample(probes[1].wavelength_nm)
      interval(a,m,depth+1)
      interval(m,b,depth+1)
    } else rows.push({...a,interval:{depth,probes,max_error,status:failed?'unresolved':'sampled'}})
  }
  const nodes = wavelengths_nm.map(sample)
  nodes.slice(1).forEach((node,i)=>interval(nodes[i],node,0))
  rows.push(nodes.at(-1))
  return {schema,kind:'calculated',source,stack,reference_planes_nm,angle_deg,polarization,
    basis:'tangential-'+polarization,convention:'exp(-i omega t), +z front to rear, sqrt(W/m), front then rear',
    atol,max_step_nm,max_depth,rows,solves:cache.size,
    unresolved_intervals:rows.filter(r=>r.interval?.status==='unresolved').length}
}
