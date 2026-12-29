'use strict'

const chain = require('./polarchain.cjs')
const focus = require('./focus.cjs')
const indexAt = require('./materials.cjs').indexAt
const tau = 2*Math.PI
const add = ([a,b],[c,d]) => [a+c,b+d]
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const scale = ([a,b],s) => [a*s,b*s]
const norm = ([a,b]) => a*a+b*b
const positive = v => Number.isFinite(v) && v>0
const complex = z => Array.isArray(z) && z.length===2 && z.every(Number.isFinite)
const apply = (J,a,b) => J.map(row => add(mul(row[0],a),mul(row[1],b)))
const array = (n,f) => Array.from({length:n},(_,i) => f(i))

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

module.exports = function crystalfocus({
  wavelength_nm,n=1,na,focal_length_nm,ex,ey,points_nm,stack,analyzer,return_rays=false
}) {
  check(stack && Array.isArray(stack.layers) && stack.layers.length<=16 &&
    Object.keys(stack).every(key => key==='layers'),
    'Supply stack.layers only. The exterior index n is shared by lens and both ports')
  check(typeof return_rays==='boolean','Expected boolean return_rays')
  const rings = ex?.length, count = ex?.[0]?.length
  check(Number.isInteger(rings) && Number.isInteger(count) && rings*count<=4096 &&
    rings>0 && count>0 && Array.isArray(points_nm) && points_nm.length>0 &&
    points_nm.length*rings*count<=2000000,'Invalid or excessive angular or spatial sampling')
  if (analyzer!==undefined) {
    check(Array.isArray(analyzer) && analyzer.length===3 && analyzer.every(complex) &&
      Math.abs(analyzer.reduce((v,z) => v+norm(z),0)-1)<1e-12,
      'Require a unit complex xyz analyzer')
  }
  const config = {wavelength_nm,n,na,focal_length_nm}
  // Reuse the Debye pupil validation and sine-condition power integral.
  const incident = focus({...config,ex,ey,points_nm:[[0,0,0]]})
  const layers = stack.layers.map(l => {
    if(l?.bias_axis!==undefined) {
      check(Array.isArray(l.bias_axis)&&l.bias_axis.length===3&&l.bias_axis.every(Number.isFinite),
        'Supply a real bias axis in laboratory xyz')
      return l
    }
    if(l?.principal_axes!==undefined||l?.principal_n!==undefined) {
      check(Array.isArray(l.principal_axes)&&Array.isArray(l.principal_n),
        'Supply a principal frame and three indices')
      return {...l,principal_n:l.principal_n.map(v=>indexAt(v,wavelength_nm))}
    }
    check(l && Array.isArray(l.axis) && l.axis.length===3 && l.axis.every(Number.isFinite),
      'Supply a real optic axis in laboratory xyz')
    return {...l,n_o:indexAt(l.n_o,wavelength_nm),n_e:indexAt(l.n_e,wavelength_nm)}
  })
  const thickness = layers.reduce((v,l) => v+l.thickness_nm,0)
  const k = tau*n/wavelength_nm
  const ratio = na/n
  const dc = ratio*ratio/((1+Math.sqrt((1-ratio)*(1+ratio)))*rings)
  const tx = array(rings,() => []), ty = array(rings,() => [])
  let reflected = 0, input = 0, max_change = 0
  const rays = []
  let previous
  for (let i=0; i<rings; i++) {
    const gap = (i+0.5)*dc, c = 1-gap, s = Math.sqrt(gap*(2-gap))
    const row = []
    for (let j=0; j<count; j++) {
      const phi = tau*j/count, u = Math.cos(phi), v = Math.sin(phi)
      const frame_axes = [[u,v,0],[-v,u,0],[0,0,1]]
      const direction = [-s*u,-s*v,c], p_axis = [c*u,c*v,s]
      const rotate=([a,b,d])=>[u*a+v*b,-v*a+u*b,d]
      const device = {task:'oblique',wavelength_nm,incident_n:n,substrate_n:n,
        angle_deg:-Math.atan2(s,c)*180/Math.PI,
        layers:layers.map(l=>l.bias_axis?{...l,bias_axis:rotate(l.bias_axis)}:l.principal_axes?
          {...l,principal_axes:l.principal_axes.map(rotate)}:{...l,axis:rotate(l.axis)})}
      // A unit-power probe extracts the full matrix. The actual coherent
      // amplitudes below are peak V/m, never reconstructed from Stokes.
      const source = {unit:'W',wavelength_nm,index:n,direction,p_axis,s_axis:frame_axes[1],
        v_convention:'conj_p_s',stokes_W:[1,0,0,0]}
      const matrix = side => chain({source,stages:[{device,frame_axes,side}]}).jones
      const r = matrix('R'), t = matrix('T')
      const x = ex[i][j], y = ey[i][j]
      const radial = add(scale(x,u),scale(y,v)), azimuthal = add(scale(x,-v),scale(y,u))
      const [rp,rs] = apply(r,radial,azimuthal)
      input += c*(norm(x)+norm(y))
      reflected += c*(norm(rp)+norm(rs))
      // The reference focus already includes the replaced host slab.
      const phase = -k*c*thickness
      const undo = [Math.cos(phase),Math.sin(phase)]
      const relative = t.map(r => r.map(z => mul(z,undo)))
      const [p,q] = apply(relative,radial,azimuthal)
      tx[i].push(add(scale(p,u),scale(q,-v)))
      ty[i].push(add(scale(p,v),scale(q,u)))
      const values = relative.flat(2)
      const compare = other => {
        max_change = Math.max(max_change,Math.hypot(...values.map((a,l) => a-other[l])))
      }
      if (i) compare(previous[j])
      if (j) compare(row[j-1])
      if (j===count-1 && count>1) compare(row[0])
      row.push(values)
      if (return_rays) rays.push({ring:i,azimuth:j,direction,p_axis,s_axis:frame_axes[1],
        t,r,host_phase_rad:-phase})
    }
    previous = row
  }
  check(positive(input),'Require a nonzero incident pupil')
  const result = focus({...config,ex:tx,ey:ty,points_nm})
  if (analyzer!==undefined) {
    for (const sample of result.samples) {
      const response = analyzer.reduce((z,[a,b],j) => add(z,mul([a,-b],sample.e_v_m[j])),[0,0])
      sample.analyzed_v_m = response
      sample.analyzed_V2_m2 = norm(response)
      check(Number.isFinite(sample.analyzed_V2_m2),'Nonfinite analyzer response')
    }
  }
  const incident_W = incident.pupil_power_w, transmitted_W = result.pupil_power_w
  const reflected_W = incident_W*reflected/input
  const remainder_W = incident_W-transmitted_W-reflected_W
  check(positive(incident_W) && Number.isFinite(remainder_W),'Unresolved pupil power')
  const warnings = ['refine_both_angular_axes']
  if (result.diagnostics.phase_sampling_warning) warnings.push('spatial_phase_step')
  if (max_change>0.5) warnings.push('rapid_jones_variation')
  if (remainder_W < -1e-9*incident_W) warnings.push('negative_power_remainder')
  return {incident_W,reflected_W,transmitted_W,remainder_W,warnings,
    samples:result.samples,pupil:{ex:tx,ey:ty},
    diagnostics:{...result.diagnostics,max_neighbor_jones_change:max_change},
    sources:stack.layers.map(l => l.principal_n?l.principal_n.map(n=>n?.source??null):[l.n_o?.source??null,l.n_e?.source??null]),
    ...(return_rays ? {rays} : {})}
}
