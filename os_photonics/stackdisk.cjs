'use strict'
const film=require('./film.cjs')
const backside=require('./backside.cjs')
const disk=require('./reflectiondisk.cjs')

// Keep one transverse wave number through both coatings. The substrate
// occupies an unused phase slot when the two returns are combined.
module.exports=function stackdisk(stack,algorithm=disk) {
  const {layers=[],incident_n=1,substrate_n,substrate_thickness_nm:h,
    back_layers=[],exit_n=1,coherence:mu,alpha_power_m_inv:alpha=0}=stack
  const media=[incident_n,...layers.map(l=>l.n),substrate_n]
  const thickness=layers.map(l=>l.thickness_nm)
  if (h===undefined) {
    if (['back_layers','exit_n','coherence','alpha_power_m_inv'].some(k=>stack[k]!==undefined))
      throw new RangeError('Specify a finite substrate thickness for rear data')
    return {media,thickness,solve:film,bounds:algorithm}
  }
  if (!(Number.isFinite(h) && h>0 && Number.isFinite(mu) && mu>=0 && mu<=1 && alpha===0))
    throw new RangeError('Finite plate requires thickness, coherence and zero attenuation')
  media.push(...back_layers.map(l=>l.n),exit_n)
  thickness.push(0,...back_layers.map(l=>l.thickness_nm))
  // T0 = (1-F)(1-B)/(1-FB) decreases with either power reflectance.
  function transmission(f,b) {
    return f>=1 || b>=1 ? 0 : (1-f)*(1-b)/(1-f*b)
  }
  function bounds(interfaces,phases) {
    const m=layers.length
    const front=algorithm(interfaces.slice(0,m+1),phases.slice(0,m))
    const back=algorithm(interfaces.slice(m+1),phases.slice(m+1))
    const [f0,f1]=front,[b0,b1]=back
    // The wrapped-Cauchy average multiplies T0 by the Poisson kernel
    // at radius mu sqrt(F B). Bound it over all round-trip phases.
    const g=mu*Math.sqrt(f1*b1)
    if (!(g<1)) return [0,1]
    const factor=(1-g)/(1+g)
    const range=[Math.max(0,1-transmission(f0,b0)/factor),1-transmission(f1,b1)*factor]
    // Incoherent -dT/dF >= (1-Bmax)^2, and conversely for B.
    if(!mu&&(front.shared||back.shared)) range.shared=[
      ...(front.shared??Array(m).fill(0)).map(v=>v*(1-b1)**2),0,
      ...(back.shared??Array(back_layers.length).fill(0)).map(v=>v*(1-f1)**2)]
    return range
  }
  return {media,thickness,solve:backside,bounds}
}
