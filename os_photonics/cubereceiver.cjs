'use strict'

const cube=require('./cubewave.cjs')
const {quadrature}=require('./voxeliter.cjs')
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0)
const add=([a,b],[c,d])=>[a+c,b+d]
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const scale=([a,b],s)=>[a*s,b*s]
const norm=([a,b])=>a*a+b*b
const phase=a=>[Math.cos(a),Math.sin(a)]
const sinc=x=>x?Math.sin(x)/x:1
function check(ok,msg) { if(!ok) throw RangeError(msg) }
const positive=x=>Number.isFinite(x)&&x>0
const unit=a=>Array.isArray(a)&&a.length===3&&a.every(Number.isFinite)&&Math.abs(dot(a,a)-1)<1e-12

// For each port, minimize or maximize the chord between the selected
// mode and the signed reference over a bounded phase interval. Express
// powers as sums of squares so that a deep null remains nonnegative.
function ports(mode,unmatched,reference_W,angle,halfwidth) {
  const signal=Math.hypot(...mode),ref=Math.sqrt(reference_W)
  const aligned=mul(mode,phase(-angle))
  const floor=unmatched+(signal-ref)**2
  function port(sign) {
    const power=(unmatched+norm(add(aligned,[sign*ref,0])))/2
    if(!halfwidth) return {power,range:[power,power]}
    const distance=Math.atan2(Math.abs(aligned[1]),-sign*aligned[0])
    const at=d=>(floor+4*signal*ref*Math.sin(d/2)**2)/2
    const low=at(Math.max(0,distance-halfwidth))
    const high=at(Math.min(Math.PI,distance+halfwidth))
    return {power,range:[Math.min(low,power),Math.max(high,power)]}
  }
  const plus=port(1),minus=port(-1)
  return {plus_W:plus.power,minus_W:minus.power,
    phase_interval:{halfwidth_rad:halfwidth,plus_W:plus.range,minus_W:minus.range}}
}

module.exports=request=>cubereceiver(request)
module.exports.fromSolution=cubereceiver
function cubereceiver({
  device,axis,x_axis:X,distance_m:D,size_m,irradiance_W_m2:I,reference_W=0,
  mode_goal=false,analyzer=[[1,0],[0,0]],reference_phase_rad=0,reference_phase_halfwidth_rad=0,wavefront='spherical',nodes=10,rtol=1e-5
},solved) {
  check(device?.task==='cubewave','require a cubewave device')
  check(unit(axis)&&unit(X)&&Math.abs(dot(axis,X))<1e-12,'require orthonormal receiver axes')
  check(positive(D)&&positive(I)&&Array.isArray(size_m)&&size_m.length===2&&size_m.every(positive),
    'require positive distance, size and irradiance')
  check(Number.isFinite(reference_W)&&reference_W>=0&&Number.isFinite(reference_phase_rad)&&
    ['spherical','plane'].includes(wavefront),'invalid reference')
  check(Number.isFinite(reference_phase_halfwidth_rad)&&reference_phase_halfwidth_rad>=0&&
    reference_phase_halfwidth_rad<=Math.PI,'phase halfwidth must lie in [0, pi]')
  check(Array.isArray(analyzer)&&analyzer.length===2&&analyzer.every(v=>Array.isArray(v)&&
    v.length===2&&v.every(Number.isFinite))&&Math.abs(norm(analyzer[0])+norm(analyzer[1])-1)<1e-12,
    'require complex unit Jones analyzer')
  check(Number.isInteger(nodes)&&nodes>=3&&nodes<=32&&positive(rtol)&&rtol<1,'invalid nodes or tolerance')
  check(typeof mode_goal==='boolean'&&(!mode_goal||device.spatial_check===true),
    'mode_goal requires spatial_check on the device')
  let apply
  // array_patch reuses its finite solve for all receiver planes.
  check(!solved || !mode_goal,'Mode goal requires a fresh solve')
  const source=solved??cube(device,mode_goal?fn=>{apply=fn}:undefined)
  if(source.status!=='computed') return {status:'source_unresolved',source}
  const Y=axis.map((_,i)=>axis[(i+1)%3]*X[(i+2)%3]-axis[(i+2)%3]*X[(i+1)%3])
  const [W,H]=size_m,area=W*H,d=device.pitch_nm
  const k=2*Math.PI*(device.background_n??1)/device.wavelength_nm
  const carrier=device.basis==='incident'?(device.direction??[0,0,1]):[0,0,0]
  const leaves=source.moments.flatMap(m=>m.children??[m])
  const radius=Math.max(0,...source.moments.map(m=>Math.hypot(...m.center_nm.map(x=>Math.abs(x)+d/2))))
  const distance_nm=D*1e9
  const far_zone_terms=[radius/distance_nm,1/(k*distance_nm),k*radius**2/(2*distance_nm)]
  check(distance_nm>radius&&k*distance_nm<1e10&&positive(area),'invalid far-zone geometry or phase range')

  function integrate(N,children) {
    const row=children?.flatMap(()=>[[0,0],[0,0],[0,0]])
    const rule=quadrature(N)
    let collected=0,selected=0,omega=0,mode=[0,0],mass=0,variance=0
    for(const a of rule) for(const b of rule) {
      const x=a.mu*W/2,y=b.mu*H/2,r=Math.hypot(D,x,y),c=D/r
      const u=axis.map((v,i)=>(D*v+x*X[i]+y*Y[i])/r)
      const weight=a.weight*b.weight*area/4
      const jac=c/(r*r)
      omega+=jac*weight
      // Back-rotate the ray polarization into a common transverse basis.
      const local=e=>e.map((v,i)=>v-dot(e,u)*(u[i]+axis[i])/(1+c))
      const ex=local(X),ey=local(Y)
      let fx=[0,0],fy=[0,0]
      const form=size=>u.reduce((p,v,j)=>p*sinc(k*size*(v-carrier[j])/2),1)
      const full=form(d),half=leaves.length>source.moments.length?form(d/2):0
      for(const {center_nm,moment_nm3,phase_coefficient_nm3,octant} of leaves) {
        const ph=scale(phase(-k*dot(u,center_nm)),octant?half:full)
        for(let j=0;j<3;j++) {
          const z=mul(ph,(phase_coefficient_nm3??moment_nm3)[j])
          fx=add(fx,scale(z,ex[j]))
          fy=add(fy,scale(z,ey[j]))
        }
      }
      const amplitude=k*k*1e-9*Math.sqrt(I*jac)
      const project=([re,im],z)=>mul([re,-im],z)
      const F=add(project(analyzer[0],fx),project(analyzer[1],fy))
      collected+=weight*amplitude**2*(norm(fx)+norm(fy))
      selected+=weight*amplitude**2*norm(F)
      // The reference phase is specified on the plane axis. Use a stable
      // path difference away from the axis, even for very small apertures.
      const excess=wavefront==='plane'?(x*x+y*y)/(r+D):0
      const path=phase(k*excess*1e9)
      if(!row) {
        // Weighted online variance after demodulation. Each sample is
        // in sqrt(W). Avoid selected_W - |mode|² near perfect overlap.
        const sample=scale(mul(F,path),amplitude*Math.sqrt(area))
        const w=a.weight*b.weight/4
        const delta=add(sample,scale(mode,-1))
        const ratio=w/(mass+w)
        variance+=mass*ratio*norm(delta)
        mode=add(mode,scale(delta,ratio))
        mass+=w
      }
      if(row) {
        const localPhase=scale(path,weight*amplitude/Math.sqrt(area))
        const projection=ex.map((e,j)=>add(project(analyzer[0],[e,0]),project(analyzer[1],[ey[j],0])))
        const factor=scale(localPhase,form(d/2)*(d/2)**3/(4*Math.PI))
        children.forEach(({center,bits,contrast,tensor},i)=>{
          const r=center.map((v,j)=>v+(bits[j]-.5)*d/2)
          const p=mul(phase(-k*dot(u,r)),factor)
          projection.forEach((e,j)=>{
            const source=tensor?projection.reduce((z,v,l)=>add(z,mul(v,tensor[l][j])),[0,0]):
              mul(e,contrast)
            row[3*i+j]=add(row[3*i+j],mul(p,source))
          })
        })
      }
    }
    if(row) return row.map(v=>mul(v,phase(k*distance_nm)))
    mode=mul(mode,phase(k*distance_nm))
    const unmatched_W=variance/mass
    return {collected,selected,omega,mode,unmatched_W,
      ...ports(mode,unmatched_W,reference_W,reference_phase_rad,reference_phase_halfwidth_rad)}
  }
  const a=integrate(nodes),b=integrate(2*nodes)
  const delta_mode=Math.hypot(...add(a.mode,scale(b.mode,-1)))
  const delta_collected_W=Math.abs(a.collected-b.collected)
  const delta_selected_W=Math.abs(a.selected-b.selected)
  const metric=Math.max(Math.abs(a.omega/b.omega-1),Math.max(delta_collected_W,delta_selected_W,
    Math.abs(norm(b.mode)-norm(a.mode)),delta_mode*Math.sqrt(b.collected))/Math.max(b.collected,Number.MIN_VALUE))
  const beat_W=2*Math.sqrt(reference_W)*mul(b.mode,phase(-reference_phase_rad))[0]
  const mean=b.selected+reference_W
  const cross_section_nm2=b.collected/I*1e18
  const edge_path=(W*W+H*H)/4/(D+Math.hypot(D,W/2,H/2))
  const phase_span_rad=wavefront==='plane'?k*1e9*edge_path:0
  const angular_span_rad=2*k*radius*Math.min(1,Math.hypot(W,H)/(2*D))
  const undersampled=phase_span_rad+angular_span_rad>nodes*Math.PI/2
  check([mean,b.plus_W,b.minus_W,b.unmatched_W,...b.phase_interval.plus_W,...b.phase_interval.minus_W,beat_W,metric,cross_section_nm2,phase_span_rad,...b.mode].every(Number.isFinite),'nonfinite receiver output')
  let goal
  if(apply) {
    const low=apply(children=>integrate(nodes,children))
    const high=apply(children=>integrate(2*nodes,children))
    const {dual_residual,change,cells,lifted}=high
    const error=(x,y)=>Math.hypot(...add(x,scale(y,-1)))
    const lift_error_sqrt_W=error(lifted,b.mode)
    const quadrature_change_sqrt_W=cells.reduce((s,c,i)=>
      s+error(c.work_sqrt_W,low.cells[i].work_sqrt_W),0)
    const scale_sqrt_W=Math.max(Number.MIN_VALUE,Math.sqrt(b.collected),Math.hypot(...change))
    const resolved=Math.max(dual_residual,low.dual_residual,lift_error_sqrt_W/scale_sqrt_W,
      quadrature_change_sqrt_W/scale_sqrt_W)<=rtol
    goal={cells,dual_residual,lift_error_sqrt_W,quadrature_change_sqrt_W,resolved,
      change_sqrt_W:change,mode_change_W:norm(add(b.mode,change))-norm(b.mode),
      beat_change_W:2*Math.sqrt(reference_W)*mul(change,phase(-reference_phase_rad))[0]}
  }
  const valid=(!goal||goal.resolved)&&metric<=rtol&&!undersampled&&Math.max(...far_zone_terms)<=.01
  return {status:valid?'computed':'unresolved',solid_angle_sr:b.omega,cross_section_nm2,
    collected_W:b.collected,selected_W:b.selected,mode_sqrt_W:b.mode,mode_W:norm(b.mode),
    reference_W,beat_W,plus_W:b.plus_W,minus_W:b.minus_W,unmatched_W:b.unmatched_W,
    phase_interval:b.phase_interval,
    ...(goal?{mode_goal:goal}:{}),diagnostics:{source:source.diagnostics,scattering_nm2:source.scattering_nm2,
      far_zone_terms,phase_span_rad,angular_span_rad,undersampled,nodes:2*nodes,metric,rtol,delta_collected_W,
      delta_selected_W,delta_plus_W:Math.abs(b.plus_W-a.plus_W),delta_minus_W:Math.abs(b.minus_W-a.minus_W),
      delta_unmatched_W:Math.abs(b.unmatched_W-a.unmatched_W),port_closure_W:b.plus_W+b.minus_W-mean,
      delta_mode_sqrt_W:delta_mode,beat_change_bound_W:2*Math.sqrt(reference_W)*delta_mode}}
}
