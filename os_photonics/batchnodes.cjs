'use strict'
// A shifted normal truncated to a fixed interval has increasing conditional
// mean (derivative = conditional variance / untruncated variance).
function means(grid,centers,w,half) {
  const left=grid[0],length=grid.at(-1)-left
  return grid.slice(1).map((b,i)=>{
    const a=grid[i],l=(a-left)/length,h=(b-left)/length
    function bound(c,sign) {
      const u=Math.SQRT2*((a-c)/w),v=Math.SQRT2*((b-c)/w)
      const mass=half(v)-half(u)
      const edge=sign<0?l:h
      if(!(mass>1e-10)) return edge
      const offset=(c-a)/(b-a),scale=w/(b-a)/Math.sqrt(8*Math.PI)
      const t=offset+scale*(Math.exp(-u*u)-Math.exp(-v*v))/mass
      const pad=1e-12*(1+Math.abs(offset)+scale)/mass
      if(!Number.isFinite(t+pad)||t< -pad||t>1+pad) return edge
      return l+(h-l)*Math.max(0,Math.min(1,t+sign*pad))
    }
    return {l,h,low:bound(centers[0],-1),high:bound(centers[1],1)}
  })
}
function flip({l,h,low,high}) {
  return {l:1-h,h:1-l,low:1-high,high:1-low}
}

// On the 02 diagonal, the P1 nodal functions are min(u,v) and
// max(u+v-1,0) in coordinates oriented toward each respective corner.
function range(x,y,diagonal) {
  const f=diagonal?Math.min:(a,b)=>Math.max(a+b-1,0)
  const blend=(a,b,t)=>a+(b-a)*t
  function chord(u,v) {
    const s=(u-x.l)/(x.h-x.l), t=(v-y.l)/(y.h-y.l)
    return blend(blend(f(x.l,y.l),f(x.h,y.l),s),blend(f(x.l,y.h),f(x.h,y.h),s),t)
  }
  return diagonal?[chord(x.low,y.low),f(x.high,y.high)]:
    [f(x.low,y.low),chord(x.high,y.high)]
}

module.exports=function loads(g,X,Y,half) {
  const {diagonal,center_x_mm,center_y_mm,radius_mm,power_W}=g
  if(!['02','13'].includes(diagonal)) throw Error('Choose receiver diagonal 02 or 13')
  const xs=means(X,center_x_mm,radius_mm[0],half)
  const ys=means(Y,center_y_mm,radius_mm[1],half)
  const sums=Array.from({length:4},()=>[0,0])
  return {
    add(i,j,[a,b]) {
      const x=xs[i],y=ys[j],pairs=[[flip(x),flip(y)],[x,flip(y)],[x,y],[flip(x),y]]
      pairs.forEach(([p,q],k)=>{
        const [l,h]=range(p,q,diagonal.includes(String(k)))
        if(!(l<=h+1e-12))throw Error('Unresolved nodal weights')
        sums[k][0]+=a*Math.max(0,l)
        sums[k][1]+=b*Math.min(1,h)
      })
    },
    result() {
      return {diagonal,nodal_absorbed_W:sums.map(([l,h])=>[
        power_W*Math.max(0,l-1e-11),power_W*Math.min(1,h+1e-11)])}
    }
  }
}
