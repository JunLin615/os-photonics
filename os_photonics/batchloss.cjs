'use strict'
const taylor=require('./taylordisk.cjs')
const {indexAt}=require('./materials.cjs')

// Use the same thickness coordinates for all spectral and angular samples.
module.exports=function coating(input,rows,totalWeight,span,errors=[]) {
  if(input.substrate_thickness_nm!==undefined||input.critical_exit)
    throw new RangeError('Taylor footprint requires a propagating half-space exit')
  const indices=[input.incident_n??1,...input.layers.map(l=>l.n),input.substrate_n]
  const rays=rows.map(({wavelength_nm:w,angle_deg:a,polarization:p,weight})=>({
    media:indices.map(m=>indexAt(m,w)),w,a,p,f:weight/totalWeight}))
  for(const {media} of rays)errors.forEach((e,i)=>{
    if(!e)return
    const [n,k]=media[i+1]
    if(!(n>Math.abs(e.delta_n)&&k>=Math.abs(e.delta_k)))
      throw new RangeError('Film shifts must remain passive at each ray')
  })
  return (boxes,process)=>{
    // Enclose each translated line segment in its circumscribed disk.
    // Different films may share a coordinate, relaxed inside this box.
    const shifts=errors.map(e=>{
      if(!e)return {mid:[0,0],radius:[0,0]}
      const [l,h]=process[e.coordinate]
      const pair=[e.delta_n,e.delta_k]
      return {mid:pair.map(x=>x*(l+h)/2),radius:pair.map(x=>x*(h-l)/2)}
    })
    const radii=shifts.map(s=>s.radius)
    const local=errors.length?rays.map(r=>({...r,media:r.media.map((m,i)=>{
      const shift=shifts[i-1]
      return shift?m.map((v,j)=>v+shift.mid[j]):m
    })})):rays
    const center=boxes.map(([l,h])=>l+(h-l)/2)
    const radius=boxes.map(([l,h])=>(h-l)/2)
    function channel(key,window) {
      let value=0,x=0,y=0,error=1e-11
      for(const {media,w,a,p,f} of local) {
        const jet=taylor(media,center,a,p,[1,1],[],key,window,undefined,radii,radius)(w,w)
        value+=f*jet.center
        x+=f*jet.slope
        y+=f*jet.angular
        error+=f*(jet.radius+Math.abs(jet.drift))
      }
      error+=Math.abs(x)+Math.abs(y)
      return [Math.max(0,value-error),Math.min(1,value+error)]
    }
    const raw=[channel('R'),channel('T'),channel('A')]
    function balance(i) {
      const [a,b]=raw[i], [c,d]=raw[(i+1)%3], [e,f]=raw[(i+2)%3]
      return [Math.max(a,1-d-f-1e-12),Math.min(b,1-c-e+1e-12)]
    }
    const power={R:balance(0),T:balance(1),A:balance(2)}
    if(span) {
      const [a,b]=channel('A',span)
      power.selected_A=[a,Math.min(b,power.A[1])]
    }
    return power
  }
}
