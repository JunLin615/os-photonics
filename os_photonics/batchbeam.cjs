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

module.exports=function beam({x_mm:x,y_mm:y,gaussian:g},X,Y) {
  check(g&&interval(g.center_x_mm)&&interval(g.center_y_mm)&&
    Array.isArray(g.radius_mm)&&g.radius_mm.length===2&&
    g.radius_mm.every(v=>Number.isFinite(v)&&v>0)&&Number.isFinite(g.power_W)&&g.power_W>0)
  const {center_x_mm:cx,center_y_mm:cy,radius_mm:[wx,wy],power_W:P}=g
  const spans=(grid,c,w)=>grid.slice(1).map((b,i)=>mass(grid[i],b,c,w))
  const xs=spans(X,cx,wx),ys=spans(Y,cy,wy)
  const [lo,hi]=product(mass(...x,cx,wx),mass(...y,cy,wy))
  const sums=[[0,0],[0,0],[0,0],[0,0]]
  return {
    add(i,j,a,b,pass,fail) {
      const [u,v]=product(xs[i],ys[j])
      const ranges=[[a,b],[1-b,1-a],[+pass,+!fail],[+fail,+!pass]]
      ranges.forEach(([p,q],k)=>{
        sums[k][0]+=p*u
        sums[k][1]+=q*v
      })
    },
    result() {
      const watts=(a,b)=>[P*clamp(a),P*clamp(b)]
      // Complementary channels must share the same intercepted power.
      const channel=k=>{
        const [a,b]=sums[k], [c,d]=sums[k^1]
        return watts(Math.max(a,lo-d)-1e-11,Math.min(b,hi-c,hi)+1e-11)
      }
      return {power_W:P,intercepted_W:watts(lo,hi),outside_W:watts(1-hi,1-lo),
        reflected_W:channel(0),transmitted_W:channel(1),on_passing_area_W:channel(2)}
    }
  }
}
