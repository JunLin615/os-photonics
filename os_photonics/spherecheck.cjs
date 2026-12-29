'use strict'

const mie = require('./mie.cjs')
const voxel = require('./voxel.cjs')
const voxeliter = require('./voxeliter.cjs')
const channels = ['extinction_nm2','scattering_nm2','absorption_nm2']
const crossSections = result => Object.fromEntries(channels.map(key => [key,result[key]]))

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

// For each (i,j), count the central contiguous column of accepted z sites.
// Integer doubled coordinates keep the inclusion test independent of roundoff.
// Only retain coordinates up to the per-solve budget.
function mask(diameter,max_cells,n) {
  const cells = []
  let count = 0
  for (let i=0; i<diameter; i++) {
    const x = 2*i+1-diameter
    for (let j=0; j<diameter; j++) {
      const y = 2*j+1-diameter
      const residual = diameter**2-x*x-y*y
      if (residual<0) continue
      const first = Math.ceil((diameter-1-Math.floor(Math.sqrt(residual)))/2)
      count += diameter-2*first
      if (count<=max_cells) {
        for (let k=first; k<diameter-first; k++) cells.push({ijk:[i,j,k],n})
      }
    }
  }
  return {count,cells}
}

module.exports = function spherecheck({
  wavelength_nm,radius_nm,n,background_n=1,diameters=[2,3,4,5],
  solver='direct',max_cells=solver==='direct' ? 64 : 256,
  iteration_rtol,balance_rtol,max_iterations,restart,
  match_volume=false,polar_nodes=12,azimuth_nodes=24,rtol,atol_nm2,volume_rtol
}) {
  check(Array.isArray(diameters) && diameters.length>0 && diameters.every((d,i) =>
    Number.isInteger(d) && d>=1 && d<=128 && (!i || d>diameters[i-1])),
    'Require increasing integer diameter counts from 1 to 128')
  const iterative = solver==='iterative'||solver==='fft'
  check(iterative || solver==='direct','Expected direct, iterative or fft solver')
  const cap = solver==='fft'?8192:iterative ? 1024 : 64
  check(Number.isInteger(max_cells) && max_cells>=1 && max_cells<=cap,'Require 1 to '+cap+' cells')
  const options = {rtol:iteration_rtol,balance_rtol,max_iterations,restart}
  if (!iterative) {
    check(Object.values(options).every(v => v===undefined),'Iteration controls require iterative solver')
  } else {
    check(iteration_rtol===undefined || (Number.isFinite(iteration_rtol) &&
      iteration_rtol>0 && iteration_rtol<1),'Expected 0 < iteration_rtol < 1')
    check(balance_rtol===undefined || (Number.isFinite(balance_rtol) && balance_rtol>=0),
      'Expected nonnegative balance_rtol')
    check(max_iterations===undefined || (Number.isInteger(max_iterations) &&
      max_iterations>=0 && max_iterations<=512),'Expected 0 to 512 iterations')
    check(restart===undefined || (Number.isInteger(restart) && restart>=1 && restart<=64),
      'Expected restart from 1 to 64')
  }
  check(typeof match_volume==='boolean','Expected boolean match_volume')
  check(Number.isInteger(polar_nodes) && polar_nodes>=2 && polar_nodes<=96 &&
    Number.isInteger(azimuth_nodes) && azimuth_nodes>=3 && azimuth_nodes<=192,
    'Expected 2 to 96 polar nodes and 3 to 192 azimuth nodes')
  const limits = [rtol,atol_nm2,volume_rtol]
  const assessed = limits.some(value => value!==undefined)
  check(!assessed || limits.every(value => Number.isFinite(value) && value>=0),
    'Supply nonnegative rtol, atol_nm2 and volume_rtol together')

  const setup = {wavelength_nm,n,background_n}
  const exact = mie({...setup,radius_nm,angles_deg:[]})
  const refined = mie({...setup,radius_nm,angles_deg:[],max_order:exact.max_order+4})
  const volume_nm3 = 4*Math.PI*radius_nm**3/3
  check(Number.isFinite(volume_nm3) && volume_nm3>0,'Unresolved sphere volume')
  const reference = {...crossSections(refined),volume_nm3,radius_nm,
    max_order:refined.max_order,angular_error_nm2:refined.angular_error_nm2,
    order_changes:Object.fromEntries(channels.map(key => [key,Math.abs(refined[key]-exact[key])]))}

  let previous = null
  const grids = diameters.map(diameter_cells => {
    const {count,cells} = mask(diameter_cells,max_cells,n)
    const nominal_pitch_nm = 2*radius_nm/diameter_cells
    const pitch_nm = match_volume ? Math.cbrt(volume_nm3/count) : nominal_pitch_nm
    const actual = count*pitch_nm**3
    const ratio = actual/volume_nm3
    const equivalent_radius_nm = match_volume ? radius_nm : radius_nm*Math.cbrt(ratio)
    const unknowns = 3*count
    const row = {diameter_cells,cells:count,unknowns,dense_matrix_bytes:16*unknowns**2,
      nominal_pitch_nm,pitch_nm,volume_nm3:actual,equivalent_radius_nm,
      nominal_volume_relative:count*nominal_pitch_nm**3/volume_nm3-1,
      volume_relative:ratio-1}
    if (count>max_cells) return {...row,status:'over_budget',reasons:['max_cells']}
    const origin_nm = Array(3).fill(-(diameter_cells-1)*pitch_nm/2)
    let result
    try {
      const model = {...setup,cells,pitch_nm,origin_nm,polar_nodes,azimuth_nodes}
      if (iterative) {
        result = voxeliter({...model,...options,max_cells,interaction:solver==='fft'?'fft':'pairs'})
        const {status,budget,iterations,matvecs,residual,history,diagnostics} = result
        row.iteration = {status,budget,iterations,matvecs,residual,history}
        // Failed solves never become a refinement baseline.
        if (status!=='converged') {
          if (status==='power_unresolved') row.balance_error_nm2 = result.balance_error_nm2
          return {...row,status:'unresolved',reasons:[status],diagnostics}
        }
      } else {
        result = voxel(model)
      }
    } catch (error) {
      if (!(error instanceof RangeError)) throw error
      return {...row,status:'unresolved',reasons:[error.message]}
    }

    const reasons = []
    if (assessed && Math.abs(row.volume_relative)>volume_rtol) reasons.push('volume')
    const errors = {}
    for (const key of channels) {
      const delta = result[key]-reference[key]
      const absolute = Math.abs(delta)
      errors[key] = {delta,absolute,relative:reference[key]===0 ? null : delta/reference[key]}
      if (assessed) {
        const limit = atol_nm2+rtol*Math.abs(reference[key])
        if (absolute>limit) reasons.push(key)
        if (reference.order_changes[key]>limit) reasons.push('reference_'+key)
      }
    }
    if (assessed && Math.abs(result.balance_error_nm2)>atol_nm2+rtol*reference.extinction_nm2) {
      reasons.push('balance')
    }
    if (assessed && Math.abs(reference.angular_error_nm2)>atol_nm2+rtol*reference.scattering_nm2) {
      reasons.push('reference_quadrature')
    }
    const refinement = previous===null ? null : {
      from_diameter_cells:previous.diameter_cells,
      changes_nm2:Object.fromEntries(channels.map(key => [key,Math.abs(result[key]-previous[key])]))
    }
    previous = {diameter_cells,...crossSections(result)}
    const status = !assessed ? 'computed' : reasons.length ? 'outside_limits' : 'within_limits'
    return {...row,status,reasons,errors,refinement,...crossSections(result),
      balance_error_nm2:result.balance_error_nm2,diagnostics:result.diagnostics}
  })

  return {reference,solver,max_cells,match_volume,polar_nodes,azimuth_nodes,
    limits:assessed ? {rtol,atol_nm2,volume_rtol} : null,grids}
}
