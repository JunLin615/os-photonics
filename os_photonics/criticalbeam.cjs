'use strict'
const film=require('./film.cjs')
const index=require('./materials.cjs').indexAt

// 1D power-normalized angular spectrum at the entrance face. Project
// onto normal flux, not onto a tangential electric intensity profile.
module.exports=function criticalbeam({source,stack,waist_nm,distance_nm=0,
                                      panels=64,turn_budget,receivers_nm=[],position_atol_nm=.1,power_atol=1e-6}){
  if(typeof source!=='string'||!source.trim()||!stack||
    ![waist_nm,position_atol_nm,power_atol].every(v=>Number.isFinite(v)&&v>0)||
    !Number.isFinite(distance_nm)||distance_nm<0||
    !Number.isInteger(panels)||panels%2||panels<8||panels>1024||
    (stack.layers?.length??0)*panels>16384||
    ['critical_exit','substrate_thickness_nm','coherence','back_layers'].some(k=>k in stack))
    throw Error('Expected sourced finite film beam, nonnegative distance and bounded panels')
  const {wavelength_nm:w,angle_deg:angle,layers=[]}=stack
  const [n,k]=index(stack.incident_n??1,w),[nc,loss]=index(stack.substrate_n,w)
  if(k||loss||!(nc<n)||!Number.isFinite(angle)||!(Math.abs(angle)<90))
    throw Error('Expected transparent high to low index and signed central angle')
  const k0=2*Math.PI/w, sigma=1/(k0*waist_nm),p0=n*Math.sin(angle*Math.PI/180)
  const low=p0-8*sigma,high=p0+8*sigma
  if(!(low>-n&&low<p0&&p0<high&&high<n))
    throw Error('Unresolved angular support or incident grazing')
  const rows=layers.map(l=>({...l,n:index(l.n,w)}))
  for(const {n:[m,k]} of rows)
    if(k===0&&[m,-m].some(p=>low<=p&&p<=high))
      throw Error('Internal layer cutoff in beam support')
  // A matched entrance spacer changes only the reference plane.
  // Remove its exact phase ramp before differentiating r. A whole
  // turn per node can otherwise alias on both angular grids.
  let spacer_nm=0
  while(rows.length&&rows[0].n[0]===n&&rows[0].n[1]===0){
    const d=rows.shift().thickness_nm
    if(!(Number.isFinite(d)&&d>=0))throw Error('Invalid entrance thickness')
    spacer_nm+=d
  }
  const cuts=[low,...[-nc,nc].filter(p=>p>low&&p<high),high]
  if(cuts.length===4)cuts.splice(2,0,0)
  // Bound the variation of a single bulk round trip per fine step.
  // dq/dp=-p/q. Find the minimum |q| on the entire support using
  // the nearest p² to Re(epsilon). Resonant feedback can amplify it.
  const pmax=Math.max(Math.abs(low),Math.abs(high))
  const pmin=low*high<=0?0:Math.min(Math.abs(low),Math.abs(high))
  let rate=0
  for(const {n:[m,k],thickness_nm:d} of rows){
    const a=m*m-k*k
    const nearest=Math.max(pmin*pmin,Math.min(pmax*pmax,a))
    const qmin=Math.sqrt(Math.hypot(a-nearest,2*m*k))
    rate+=2*k0*d*pmax/qmin
  }
  let phase_step_rad=0
  if(turn_budget!==undefined&&(!(Number.isInteger(turn_budget)&&turn_budget>=16&&
    turn_budget<=4096&&turn_budget*rows.length<=65536)||pmin<=nc||rows.some(l=>l.n[1])))
    throw Error('turn_budget requires a bounded, transparent all-TIR spectrum')
  if(!Array.isArray(receivers_nm)||receivers_nm.length>32||
     receivers_nm.length&&(!turn_budget||spacer_nm||receivers_nm.some(x=>
       !Number.isFinite(x)||Math.abs(k0*x*sigma*8)>1e8)))
    throw Error('Use at most 32 resolved receiver offsets with turn_budget and no entrance spacer')
  const safe=require('./reflectionturn.cjs')([[n,0],...rows.map(l=>l.n),[nc,0]],
    rows.map(l=>l.thickness_nm),k0,stack.polarization)
  const risks=[]
  const samples=new Map()
  function at(p){
    if(samples.has(p))return samples.get(p)
    const r=film({wavelength_nm:w,incident_n:n,substrate_n:nc,layers:rows,
      polarization:stack.polarization,angle_deg:180/Math.PI*Math.asin(p/n),
      critical_exit:Math.abs(p)===nc})
    const result={p,W:Math.exp(-.5*((p-p0)/sigma)**2),
      slope:p/Math.sqrt((n-p)*(n+p)),r:r.r,R:r.R,T:r.T,A:r.A}
    samples.set(p,result)
    return result
  }
  function integrate(count){
    let mass=0,R=0,T=0,A=0,moment=0,drift=0,tir=0
    for(let i=1;i<cuts.length;i++){
      const a=cuts[i-1],b=cuts[i],span=b-a
      if(span<1e-12*sigma)throw Error('Unresolved interval at critical angle')
      const fromRight=Math.abs(b)===nc
      const cusp=fromRight||Math.abs(a)===nc
      const dir=fromRight?-1:1
      let previous,left
      for(let j=0;j<=count;j++){
        const t=j/count,u=cusp?t*t:t
        const p=j===0?(fromRight?b:a):j===count?(fromRight?a:b):fromRight?b-span*u:a+span*u
        const v=at(p)
        const weight=v.W*span*(cusp?2*t:1)*(j===0||j===count?1:j%2?4:2)/(3*count)
        mass+=weight
        R+=weight*v.R
        T+=weight*v.T
        A+=weight*v.A
        drift+=weight*v.slope*v.R
        if(Math.abs((a+b)/2)>nc)tir+=weight
        if(previous){
          if(!(dir*(v.p-previous.p)>0))throw Error('Repeated angular node')
          if(count===2*panels)phase_step_rad=Math.max(phase_step_rad,rate*Math.abs(v.p-previous.p))
          if(count===2*panels&&!safe(previous.p,v.p))
            risks.push([Math.min(previous.p,v.p),Math.max(previous.p,v.p)])
          if(j%2)left=previous
          else{
            // Simpson integral of W Im(conj(r) dr). Differentiate
            // the complex quadratic through this triple, never arg r.
            const cross=(a,b)=>a.r[0]*b.r[1]-a.r[1]*b.r[0]
            const ab=cross(left,previous),bc=cross(previous,v),ac=cross(left,v)
            moment-=dir*(left.W*(4*ab-ac)+4*previous.W*(ab+bc)+v.W*(4*bc-ac))/6
          }
        }
        previous=v
      }
    }
    if(!(R>1e-14*mass))throw Error('Unresolved reflected beam')
    const interface_shift_nm=moment/(k0*R),slope=drift/R
    const shift_nm=interface_shift_nm+2*spacer_nm*slope
    const centroid_nm=shift_nm+distance_nm*slope
    if(!Number.isFinite(centroid_nm))throw Error('Unresolved beam position')
    return {R:R/mass,T:T/mass,A:A/mass,above_critical:tir/mass,
      interface_shift_nm,shift_nm,slope,centroid_nm,balance_error:1-(R+T+A)/mass}
  }
  const coarse=integrate(panels),fine=integrate(2*panels)
  const position_change_nm=Math.max(Math.abs(coarse.interface_shift_nm-fine.interface_shift_nm),
    Math.abs(coarse.shift_nm-fine.shift_nm),
    Math.abs(coarse.centroid_nm-fine.centroid_nm))
  const power_change=Math.max(...['R','T','A','above_critical'].map(k=>Math.abs(coarse[k]-fine[k])))
  const winding=turn_budget===undefined?undefined:
    require('./tirshift.cjs')(at,safe,low,p0,high,sigma,k0,turn_budget,receivers_nm)
  return {...(winding?{winding}:{}),source,panels,evaluations:samples.size,critical_deg:Math.asin(nc/n)*180/Math.PI,
    unresolved_p:risks,spacer_nm,phase_step_rad,support:cuts,coarse,...fine,position_change_nm,power_change,
    status:!risks.length&&phase_step_rad<=Math.PI/2&&position_change_nm<=position_atol_nm&&power_change<=power_atol?'sampled':'unresolved'}
}
