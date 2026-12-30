'use strict'
const check=ok=>{if(!ok) throw new RangeError('Invalid Gaussian footprint')}
const interval=v=>Array.isArray(v)&&v.length===2&&v.every(Number.isFinite)&&v[0]<=v[1]
const clamp=v=>Math.min(1,Math.max(0,v))

// Positive scaled erf series, omitted tail at |u|>=6 is below 3e-17.
function half(u) {
  if(Math.abs(u)>=6) return Math.sign(u)/2
  let term=u*Math.exp(-u*u)/Math.sqrt(Math.PI),sum=term
  for(let i=1;i<=200;i++) {
    term*=2*u*u/(2*i+1)
    sum+=term
    if(Math.abs(term)<=Math.abs(sum)*1e-16) break
  }
  return sum
}

// Integrated mass decreases with distance of the beam from the interval midpoint.
function mass(a,b,[l,h],w) {
  const mid=a+(b-a)/2
  const fraction=c=>half(Math.SQRT2*((b-c)/w))-half(Math.SQRT2*((a-c)/w))
  const low=Math.min(fraction(l),fraction(h))
  const high=fraction(Math.min(h,Math.max(l,mid)))
  check(Number.isFinite(low+high))
  return [clamp(low-5e-14),clamp(high+5e-14)]
}
const product=(x,y)=>[x[0]*y[0],x[1]*y[1]]

module.exports=function beam({x_mm:x,y_mm:y,gaussian:g,layer_span:span},X,Y) {
  check(g&&interval(g.center_x_mm)&&interval(g.center_y_mm)&&
    Array.isArray(g.radius_mm)&&g.radius_mm.length===2&&
    g.radius_mm.every(v=>Number.isFinite(v)&&v>0)&&Number.isFinite(g.power_W)&&g.power_W>0)
  const {center_x_mm:cx,center_y_mm:cy,radius_mm:[wx,wy],power_W:P}=g
  const spans=(grid,c,w)=>grid.slice(1).map((b,i)=>mass(grid[i],b,c,w))
  const xs=spans(X,cx,wx),ys=spans(Y,cy,wy)
  const [lo,hi]=product(mass(...x,cx,wx),mass(...y,cy,wy))
  check(g.influence===undefined||g.diagonal!==undefined)
  const loads=g.diagonal===undefined?null:require('./batchnodes.cjs')(g,X,Y,half)
  const sums=Array.from({length:6},()=>[0,0])
  return {
    add(i,j,{R,T,A,selected_A},pass,fail) {
      const [u,v]=product(xs[i],ys[j])
      if(loads) loads.add(i,j,[u,v],selected_A??A)
      const ranges=[R,T,[+pass,+!fail],[+fail,+!pass],A,selected_A??[0,0]]
      ranges.forEach(([p,q],k)=>{
        sums[k][0]+=p*u
        sums[k][1]+=q*v
      })
    },
    result() {
      const watts=(a,b)=>[P*clamp(a),P*clamp(b)]
      // Complementary channels must share the same intercepted power.
      const channel=k=>{
        const [a,b]=sums[k]
        const others=k===2?[3]:k===5?[]:[0,1,4].filter(h=>h!==k)
        const [c,d]=others.length?others.reduce(([x,y],h)=>[x+sums[h][0],y+sums[h][1]],[0,0]):[0,1]
        return watts(Math.max(a,lo-d)-1e-11,Math.min(b,hi-c,hi)+1e-11)
      }
      return {...(loads?loads.result():{}),power_W:P,intercepted_W:watts(lo,hi),outside_W:watts(1-hi,1-lo),
        reflected_W:channel(0),transmitted_W:channel(1),absorbed_W:channel(4),
        ...(span?{selected_absorbed_W:channel(5)}:{}),on_passing_area_W:channel(2)}
    }
  }
}
