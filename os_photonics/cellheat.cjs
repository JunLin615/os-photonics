'use strict'

const finite = require('./finite.cjs')

function check(ok, message) {
  if (!ok) throw new RangeError(message)
}

const vec3 = a => Array.isArray(a) && a.length===3 && a.every(Number.isFinite)
const dot = (a,b) => a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
const cross = ([x,y,z],[a,b,c]) => [y*c-z*b,z*a-x*c,x*b-y*a]

function checkAxes(axes) {
  check(Array.isArray(axes) && axes.length===3 && axes.every(vec3), 'Provide three bench vectors')
  axes.forEach((axis,i) => axes.forEach((other,j) => {
    check(Math.abs(dot(axis,other)-(i===j ? 1 : 0))<=1e-12, 'Axes must be orthonormal')
  }))
  check(dot(cross(axes[0],axes[1]),axes[2])>0, 'Expected right-handed axes')
}

module.exports = function cellheat({
  device, source, irradiance_W_m2, width_m, origin_m, axes_bench,
  width_samples=1, sheet_z_m, balance_rtol=1e-8
}) {
  check(typeof source==='string' && source.trim(), 'Missing source provenance')
  check(Number.isFinite(irradiance_W_m2) && irradiance_W_m2>=0, 'Expected nonnegative irradiance')
  check(Number.isFinite(width_m) && width_m>0, 'Expected positive invariant width')
  check(Number.isInteger(width_samples) && width_samples>=1 && width_samples<=256,
    'Expected 1 to 256 width samples')
  check(Number.isFinite(balance_rtol) && balance_rtol>=0, 'Invalid balance_rtol')
  check(sheet_z_m===undefined || Number.isFinite(sheet_z_m), 'Invalid local sheet coordinate')
  check(vec3(origin_m), 'Expected device center in bench meters')
  checkAxes(axes_bench)
  check(device && Array.isArray(device.indices), 'Provide finite device inputs')
  const optical = finite(device)
  const {cell_absorption_nm,absorption_nm,extinction_nm,scattering_nm} = optical
  const scale = 1e-9*irradiance_W_m2*width_m
  const total_W = scale*absorption_nm
  const extinction_W = scale*extinction_nm
  const scattering_W = scale*scattering_nm
  const balance_error_W = extinction_W-scattering_W-total_W
  check([scale,total_W,extinction_W,scattering_W].every(Number.isFinite), 'Power overflow')
  check(Math.abs(optical.balance_error_nm)<=balance_rtol*Math.max(Math.abs(extinction_nm),
    scattering_nm+absorption_nm), 'Optical power unresolved, refine directions and check grid')

  const nz = cell_absorption_nm.length, nx = cell_absorption_nm[0].length
  const pitch = device.pitch_nm*1e-9
  const dy = width_m/width_samples
  const [ex,ey,ez] = axes_bench
  const points_m = [], power_W = []
  let max_projection_m = 0
  for (let j=0; j<nz; j++) {
    const z = (j-(nz-1)/2)*pitch
    const mappedZ = sheet_z_m ?? z
    max_projection_m = Math.max(max_projection_m,Math.abs(mappedZ-z))
    for (let i=0; i<nx; i++) {
      const x = (i-(nx-1)/2)*pitch
      const power = cell_absorption_nm[j][i]*scale/width_samples
      check(power>=0 && Number.isFinite(power), 'Invalid absorbed power')
      for (let m=0; m<width_samples; m++) {
        const y = (m-(width_samples-1)/2)*dy
        const point = origin_m.map((v,k) => v+x*ex[k]+y*ey[k]+mappedZ*ez[k])
        check(vec3(point), 'Coordinate overflow')
        points_m.push(point)
        power_W.push(power)
      }
    }
  }

  const sum_W = power_W.reduce((s,p) => s+p,0)
  const mapping_error_W = sum_W-total_W
  check(Math.abs(mapping_error_W)<=1e-10*total_W, 'Mapped and optical absorption differ')
  const centroid_m = sum_W===0 ? null : origin_m.map((v,k) =>
    v+points_m.reduce((s,p,i) => s+(p[k]-v)*(power_W[i]/sum_W),0))
  const cell_radius_m = Math.hypot(pitch,pitch,dy)/2
  check((centroid_m===null || vec3(centroid_m)) && Number.isFinite(max_projection_m),
    'Unresolved spatial mapping')
  return {heat:{frame:'bench',source,points_m,power_W,total_W}, centroid_m,
    extinction_W, scattering_W, balance_error_W, mapping_error_W,
    cell_radius_m, max_projection_m}
}
