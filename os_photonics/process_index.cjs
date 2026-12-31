'use strict'
const configure=require('./stackdisk.cjs')
const {indexAt}=require('./materials.cjs')

// Absolute film-index shifts on shared continuous coordinates. The
// transverse wave number stays fixed because the incident index is known.
module.exports=function compileIndex(stack,row,errors,axes){
  const {wavelength_nm:w,angle_deg:a,polarization:p,coherence=stack.coherence}=row
  const plate=stack.substrate_thickness_nm!==undefined
  const {media,thickness,bounds}=configure(plate?{...stack,coherence}:stack)
  const shifts=errors.slice(),offsets=axes.map((_,i)=>i)
  if(plate){
    shifts.splice(stack.layers.length,0,null)
    offsets.splice(stack.layers.length,0,null)
  }
  const n=media.map(m=>{
    const [v,k]=indexAt(m,w)
    if(k!==0)throw new RangeError('Index bounds require transparent layers')
    return v
  })
  const x=Math.abs(n[0]*Math.sin(a*Math.PI/180))
  const q=v=>Math.sqrt((v-x)*(v+x))
  const logY=v=>Math.log(p==='s'?q(v):v*v/q(v))
  for(const [i,v] of n.entries()){
    const low=v-Math.abs(shifts[i-1]?.delta_n??0)
    if(!(low>x&&q(low)>1e-5*low))throw new RangeError('Index range must stay propagating')
  }
  return (box,deltas)=>{
    const phases=[]
    const admittance=n.map((v,i)=>{
      const j=i-1,shift=shifts[j]
      const span=shift?box[shift.coordinate].map(z=>v+z*shift.delta_n):[v,v]
      const l=Math.min(...span),h=Math.max(...span)
      if(i>0&&i<n.length-1){
        const k=offsets[j],d=thickness[j]
        phases.push([l,h].map((u,t)=>4*Math.PI*q(u)/w*(d*box[0][t]+(k===null?0:deltas[k][t]))))
      }
      const values=[logY(l),logY(h)]
      // p admittance n²/sqrt(n²-x²) has a minimum at sqrt(2)*x.
      const turning=Math.SQRT2*x
      if(p==='p'&&l<turning&&turning<h)values.push(logY(turning))
      return [Math.min(...values),Math.max(...values)]
    })
    const interfaces=admittance.slice(1).map(([l,h],i)=>
      [(admittance[i][0]-h)/2,(admittance[i][1]-l)/2])
    return bounds(interfaces,phases)
  }
}
