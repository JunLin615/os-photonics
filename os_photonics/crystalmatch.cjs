'use strict'
// Optimize power in a prescribed aperture pattern through a fixed stack.
// Pupil power defines the inner product. The diagonal per-pixel weight
// commutes with the local Jones matrix but not with pixel resampling.
const crystal=require('./crystalfocus.cjs')
const add=([a,b],[x,y])=>[a+x,b+y]
const mul=([a,b],[x,y])=>[a*x-b*y,a*y+b*x]
const conj=([x,y])=>[x,-y]
const scale=([x,y],s)=>[x*s,y*s]
const norm=([a,b])=>a*a+b*b
function rotate([x,y],u,v) {
  return [add(scale(x,u),scale(y,v)),add(scale(x,-v),scale(y,u))]
}
module.exports=function match({stack,wavelength_nm,focus},fine) {
  const {ex,ey,n=1,na,focal_length_nm}=focus
  const wave=crystal({stack,wavelength_nm,n,na,focal_length_nm,ex,ey,
    points_nm:[[0,0,0]],return_rays:true})
  const {matched_focus:m,pixel_limit}=fine
  const adjoint=ex.map(row=>row.map(()=>null))
  let beta=[0,0],phaseSum=0,best=0,power=0
  const coefficients=[]
  for(const {ring:i,azimuth:j,direction,t,host_phase_rad:a} of wave.rays) {
    const phi=2*Math.PI*j/ex[i].length,u=Math.cos(phi),v=Math.sin(phi)
    const goal=rotate([m.ex[i][j],m.ey[i][j]],u,v)
    const back=t[0].map((_,k)=>mul([Math.cos(a),Math.sin(a)],
      add(mul(conj(t[0][k]),goal[0]),mul(conj(t[1][k]),goal[1]))))
    const field=rotate(back,u,-v)
    const z=add(mul(conj(field[0]),ex[i][j]),mul(conj(field[1]),ey[i][j]))
    const magnitude=Math.hypot(...z)
    const weight=direction[2]
    power+=weight*(norm(m.ex[i][j])+norm(m.ey[i][j]))
    best+=weight*(norm(field[0])+norm(field[1]))
    phaseSum+=weight*magnitude
    beta=add(beta,scale(z,weight))
    adjoint[i][j]=field
    coefficients.push(magnitude?scale(conj(z),1/magnitude):[1,0])
  }
  const limit=pixel_limit*best/power
  const phase_limit=pixel_limit*(phaseSum/power)**2/fine.pupil_W
  const eta=pixel_limit*norm(beta)/power**2/fine.pupil_W
  if(!(Number.isFinite(limit)&&limit<=pixel_limit+1e-8&&phase_limit<=limit+1e-8&&eta<=phase_limit+1e-8))
    throw Error('Invalid matched power')
  const pupil={n,na,focal_length_nm}
  const corrected=grid=>grid.map((row,i)=>row.map((z,j)=>mul(z,coefficients[i*row.length+j])))
  const unit=k=>adjoint.map(row=>row.map(pair=>scale(pair[k],Math.sqrt(power/best))))
  return {eta,phase_limit,limit,transmission:wave.transmitted_W/wave.incident_W,
    reflection:wave.reflected_W/wave.incident_W,diagnostics:wave.diagnostics,warnings:wave.warnings,
    corrected_focus:{...pupil,ex:corrected(ex),ey:corrected(ey)},
    matched_focus:best?{...pupil,ex:unit(0),ey:unit(1)}:null}
}
