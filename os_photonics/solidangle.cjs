'use strict'

const direct = require('./voxel.cjs')
const iterative = require('./voxeliter.cjs')
const dot = (a,b) => a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
const cross = (a,b) => [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
const unit = a => a.map(x => x/Math.hypot(...a))

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

// Gauss-Legendre integration in cos(theta). Newton iteration uses Legendre polynomials by recurrence.
function quadrature(n) {
  return Array.from({length:n},(_,i) => {
    let x = Math.cos(Math.PI*(i+0.75)/(n+0.5))
    for (let j=0; j<30; j++) {
      let P = 1, prev = 0
      for (let l=1; l<=n; l++) {
        const next = ((2*l-1)*x*P-(l-1)*prev)/l
        prev = P
        P = next
      }
      const derivative = n*(prev-x*P)/(1-x*x)
      if (Math.abs(P/derivative)<2e-15) {
        return {mu:x,weight:2/((1-x*x)*derivative**2)}
      }
      x -= P/derivative
    }
    throw new RangeError('Angular quadrature did not converge')
  })
}

// Local p = e_theta, s = e_phi. Both projections remove the longitudinal
// part of the coherent moment sum without a separate transverse projector.
function integrate(moments,k,axis,x,y,height,n,m,offset) {
  let P = 0, S = 0, U = 0, V = 0
  for (const {mu,weight} of quadrature(n)) {
    const t = height*(1-mu)/2
    const c = 1-t, s = Math.sqrt(t*(2-t))
    const w = Math.PI*height*weight/m*k**4
    for (let j=0; j<m; j++) {
      const phi = 2*Math.PI*(j+offset)/m
      const a = Math.cos(phi), b = Math.sin(phi)
      const radial = x.map((v,l) => a*v+b*y[l])
      const u = axis.map((v,l) => c*v+s*radial[l])
      const p = axis.map((v,l) => c*radial[l]-s*v)
      const q = x.map((v,l) => -b*v+a*y[l])
      const re = [0,0,0], im = [0,0,0]
      for (const {center_nm,moment_nm3} of moments) {
        const phase = -k*dot(u,center_nm)
        const C = Math.cos(phase), D = Math.sin(phase)
        for (let h=0; h<3; h++) {
          const [r,i] = moment_nm3[h]
          re[h] += C*r-D*i
          im[h] += D*r+C*i
        }
      }
      const pr = dot(p,re), pi = dot(p,im), sr = dot(q,re), si = dot(q,im)
      P += w*(pr*pr+pi*pi)
      S += w*(sr*sr+si*si)
      U += 2*w*(pr*sr+pi*si)
      V += 2*w*(pr*si-pi*sr)
    }
  }
  check([P,S,U,V,P+S].every(Number.isFinite),'Nonfinite angular integral')
  return {collected_nm2:P+S,p_nm2:P,s_nm2:S,Q_nm2:P-S,U_nm2:U,V_nm2:V}
}

module.exports = function solidangle({
  axis,na,solver='direct',cone_polar=8,cone_azimuth=16,cone_rtol=1e-6,
  cone_atol_nm2=0,background_n=1,...input
}) {
  check(solver==='direct' || solver==='iterative','Expected direct or iterative solver')
  check(Array.isArray(axis) && axis.length===3 && axis.every(Number.isFinite) &&
    Math.abs(Math.hypot(...axis)-1)<1e-12,'Expected unit xyz axis')
  check(Number.isFinite(background_n) && background_n>0 && Number.isFinite(na) &&
    na>=0 && na<=background_n,'Expected 0 <= na <= background_n')
  check(Number.isInteger(cone_polar) && cone_polar>=2 && cone_polar<=48 &&
    Number.isInteger(cone_azimuth) && cone_azimuth>=3 && cone_azimuth<=96,
    'Expected 2 to 48 cone_polar and 3 to 96 cone_azimuth')
  check([cone_rtol,cone_atol_nm2].every(v => Number.isFinite(v) && v>=0),
    'Expected nonnegative cone limits')
  const result = (solver==='direct' ? direct : iterative)({...input,background_n,fields:false})
  const {status,budget,residual,iterations,matvecs,diagnostics,scattering_nm2,
    extinction_nm2,absorption_nm2,balance_error_nm2,polar_nodes,azimuth_nodes} = result
  const source = {solver,status:status??'computed',budget,residual,iterations,matvecs,
    diagnostics,scattering_nm2,extinction_nm2,absorption_nm2,balance_error_nm2,
    polar_nodes,azimuth_nodes}
  if (solver==='iterative' && status!=='converged') return {status:'source_unresolved',source}

  axis = unit(axis)
  const x = unit(cross(Math.abs(axis[2])<0.9 ? [0,0,1] : [0,1,0],axis))
  const y = cross(axis,x)
  const ratio = na/background_n
  const height = ratio**2/(1+Math.sqrt(1-ratio**2))
  const k = 2*Math.PI*background_n/input.wavelength_nm
  const n = cone_polar, m = cone_azimuth
  const run = (i,j,offset) => integrate(result.moments,k,axis,x,y,height,i,j,offset)
  const fine = run(2*n,2*m,0.5)
  const limit_nm2 = cone_atol_nm2+cone_rtol*fine.collected_nm2
  const reasons = []
  function difference(other,name) {
    const change = {}
    for (const key of Object.keys(fine)) {
      change[key] = Math.abs(fine[key]-other[key])
      if (change[key]>limit_nm2) reasons.push(name+'_'+key)
    }
    return change
  }
  const changes = {polar:difference(run(n,2*m,0.5),'polar'),
    azimuth:difference(run(2*n,m,0),'azimuth')}
  const full_limit_nm2 = cone_atol_nm2+cone_rtol*scattering_nm2
  if (Math.abs(balance_error_nm2)>full_limit_nm2) reasons.push('source_balance')
  if (fine.collected_nm2>scattering_nm2+limit_nm2) reasons.push('exceeds_scattering')
  return {status:reasons.length ? 'unresolved' : 'within_limits',reasons,source,
    axis,na,background_n,half_angle_rad:Math.asin(ratio),solid_angle_sr:2*Math.PI*height,
    ...fine,fraction:scattering_nm2===0 ? null : fine.collected_nm2/scattering_nm2,
    quadrature:{polar:2*n,azimuth:2*m,x_axis:x,changes,limit_nm2,full_limit_nm2}}
}
