'use strict'

// Peak phasors at the centre of the material box, exp(-i omega t).
// Sum each lossy electric sample with its physical weight before
// reducing to a single phase-dependent response per material cell.
const open=require('./open2d.cjs')
function check(ok,msg) { if (!ok) throw new RangeError(msg) }
const dot=([x,y],[u,v])=>[x*u+y*v,x*v-y*u] // conj(a) b

module.exports=function twobeam({device,beams,source,length_y_m,center_m,
  coherence=1,phase_rad=0}) {
  check(Array.isArray(beams) && beams.length===2,'Expected two incident plane waves')
  check(Number.isFinite(phase_rad) && Number.isFinite(coherence) &&
    coherence>=0 && coherence<=1,'Invalid mutual coherence')
  check(device && Array.isArray(device.indices) && device.angle_deg===undefined && device.absorption===undefined,
    'Use explicit indices. Specify incident angles and irradiances only in beams')
  const solves=beams.map(({angle_deg,incident_W_m2})=>{
    check(Number.isFinite(angle_deg),'Expected two finite angles')
    return open({...device,angle_deg,absorption:{source,incident_W_m2,length_y_m,center_m}})
  })
  check(solves.every(r=>r.status==='converged'),'Resolve each illumination before superposition')
  const [a,b]=solves.map(r=>r.absorption)
  const [nx,,nz]=a.grid.shape, tm=solves[0].polarization==='TM'
  const c=Math.cos(phase_rad), s=Math.sin(phase_rad)
  const V=a.cell_volume_m3
  const cross_W=[], power_W=[]
  let re=0,im=0
  for (let z=0;z<nz;z++) for (let x=0;x<nx;x++) {
    const i=z*nx+x
    function components(f) {
      return tm ? [f.Ex_V_m[z][x],f.Ex_V_m[z+1][x],f.Ez_V_m[z][x],f.Ez_V_m[z][x+1]]
        : [f.Ey_V_m[z][x]]
    }
    const u=components(a.field), v=components(b.field)
    const weight=a.effective_conductivity_S_m[i]*V/(tm ? 4 : 2)
    let r=0,t=0
    for (let j=0;j<u.length;j++) {
      const [dr,dt]=dot(u[j],v[j])
      r+=weight*dr
      t+=weight*dt
    }
    cross_W.push([r,t])
    re+=r
    im+=t
    const offset=a.power_W[i]+b.power_W[i]
    const watts=offset+2*coherence*(r*c-t*s)
    check(Number.isFinite(watts) && watts>=-1e-12*offset,'Invalid local power')
    power_W.push(Math.max(watts,0))
  }
  const mean_W=a.total_W+b.total_W, modulation_W=2*coherence*Math.hypot(re,im)
  check(Number.isFinite(mean_W) && modulation_W<=mean_W*(1+1e-12),'Invalid absorption contrast')
  const maximum_phase_rad=modulation_W>0 ? -Math.atan2(im,re) : null
  return {source,beams,phase_rad,coherence,polarization:solves[0].polarization,
    grid:{...a.grid,generation_W_m3:power_W.map(w=>w/V)},
    power_W,cross_W,total_W:power_W.reduce((a,b)=>a+b,0),
    separate_W:[a.total_W,b.total_W],mean_W,modulation_W,maximum_phase_rad,
    max_W:mean_W+modulation_W,min_W:Math.max(0,mean_W-modulation_W),
    visibility:mean_W>0 ? modulation_W/mean_W : null,
    single_beam_flux_errors_W:[a.flux_error_W,b.flux_error_W]}
}
