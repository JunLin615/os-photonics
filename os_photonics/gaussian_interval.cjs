'use strict'
// Normal probability over an interval, without subtraction in the wings.
// Integrate directly over panels no longer than one standard deviation.
const roots=[.1834346424956498,.525532409916329,.7966664774136267,.9602898564975363]
const weights=[.362683783378362,.3137066458778873,.2223810344533745,.1012285362903763]
function probability(a,b){
  a=Math.max(-10,a);b=Math.min(10,b)
  if(!(b>a))return 0
  const count=Math.ceil(b-a),h=(b-a)/(2*count)
  let sum=0
  for(let j=0;j<count;j++){
    const x=a+(2*j+1)*h
    for(let i=0;i<4;i++){
      const d=h*roots[i]
      sum+=weights[i]*(Math.exp(-.5*(x-d)**2)+Math.exp(-.5*(x+d)**2))
    }
  }
  return h*sum/Math.sqrt(2*Math.PI)
}
module.exports=probability
