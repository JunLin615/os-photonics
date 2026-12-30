'use strict'
// Project the outgoing field on the incident beam and its time reverse.
// The forward direct wave contributes exactly one in normalized units.
module.exports=function mode(power_W,extinction_W,forward,reverse){
  const channel=([x,y],incident)=>({
    amplitude:[incident+x,y],power_W:power_W*((incident+x)**2+y*y),
    scattered_amplitude:[x,y],scattered_W:power_W*(x*x+y*y)})
  const extinction_error_W=extinction_W+2*power_W*forward[0]
  if(![...forward,...reverse,extinction_error_W].every(Number.isFinite))
    throw Error('Unresolved mode projection')
  return {forward:channel(forward,1),reverse:channel(reverse,0),extinction_error_W}
}
