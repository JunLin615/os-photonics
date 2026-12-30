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
  const [r,s]=Array.isArray(w)?w:[w,w]
  const fraction=(c,d)=>half(Math.SQRT2*((b-c)/d))-half(Math.SQRT2*((a-c)/d))
  const low=Math.min(fraction(l,r),fraction(h,r),fraction(l,s),fraction(h,s))
  const c=Math.min(h,Math.max(l,mid))
  let high=Math.max(fraction(c,r),fraction(c,s))
  if(s>r&&(c<a||c>b)){
    // Outside the cell, broadening first adds then removes power.
    const near=c<a?a-c:c-b,far=c<a?b-c:c-a
    const delta=(b-a)/near
    const ratio=delta/Math.log1p(delta)
    const peak=near*Math.sqrt(2*(1+far/near)*ratio)
    // Use unity if the stationary radius cannot be resolved.
    if(!Number.isFinite(peak)||!(peak>0))high=1
    else high=Math.max(high,fraction(c,Math.max(r,Math.min(s,peak))))
  }
  check(Number.isFinite(low+high))
  return [clamp(low-5e-14),clamp(high+5e-14)]
}
const product=(x,y)=>[x[0]*y[0],x[1]*y[1]]

// Reference image in the coating plane, before the coating modifies it.
// The right/left mass ratio increases with center for equal Gaussian widths.
function register(sensor,prior,w) {
  const {source,edges_mm,left_e:L,right_e:R,saturated,simultaneous}=sensor??{}
  if(!(typeof source==='string'&&source.trim()&&simultaneous===true&&saturated===false&&
       Array.isArray(edges_mm)&&edges_mm.length===3&&edges_mm.every(Number.isFinite)&&
       edges_mm[0]<edges_mm[1]&&edges_mm[1]<edges_mm[2]&&
       [L,R].every(v=>interval(v)&&v[0]>0&&v[1]<=1e16)))
    throw Error('Require simultaneous calibrated positive split readings and no saturation')
  const [a,b,c]=edges_mm
  if(mass(a,c,prior,w)[0]<1e-9)throw Error('Reference aperture unresolved over center prior')
  function excluded(x,low,width=w){
    // Equal half widths order the two distributions of |position-x|.
    // Their mass ratio is monotone in inverse squared radius.
    if(Array.isArray(width)&&b-a===c-b)
      return width.every(r=>excluded(x,low,r))
    const left=mass(a,b,[x,x],width),right=mass(b,c,[x,x],width)
    return low?right[1]*L[1]<left[0]*R[0]:right[0]*L[0]>left[1]*R[1]
  }
  // Each excluded point certifies the entire outward half interval.
  function cut(low){
    let [l,h]=prior
    if(excluded(low?h:l,low))throw Error('Incompatible split readings and center prior')
    if(!excluded(low?l:h,low))return low?l:h
    for(let i=0;i<56;i++){
      const m=l/2+h/2
      if(excluded(m,low)===low)l=m
      else h=m
    }
    return low?l:h
  }
  const allowed=[cut(true),cut(false)]
  if(allowed[0]>allowed[1])throw Error('Incompatible split readings')
  return allowed
}

// A reference slit extending through the beam in the orthogonal
// coordinate. With the center inside, its fraction decreases with w.
function measureWidth(sensor,centers,width){
  const {source,edges_mm,incident_fraction:q,simultaneous,saturated}=sensor
  if(!(typeof source==='string'&&source.trim()&&simultaneous===true&&saturated===false&&
       interval(q)&&q[0]>0&&q[1]<=1&&interval(edges_mm)&&edges_mm[0]<edges_mm[1]&&
       edges_mm[0]<=centers[0]&&centers[1]<=edges_mm[1]))
    throw Error('Require unsaturated calibrated reference slit spanning the center interval')
  const prior=Array.isArray(width)?width:[width,width]
  function end(low){
    let [l,h]=prior
    const ruled=w=>{
      const bounds=mass(...edges_mm,centers,w)
      return low?bounds[0]>q[1]:bounds[1]<q[0]
    }
    if(ruled(low?h:l))throw Error('Incompatible slit fraction and radius')
    if(!ruled(low?l:h))return low?l:h
    for(let i=0;i<56;i++){
      const m=l/2+h/2
      if(ruled(m)===low)l=m
      else h=m
    }
    return low?l:h
  }
  return {source,axis:sensor.axis,prior_mm:prior,radius_mm:[end(true),end(false)]}
}

module.exports=function beam({x_mm:x,y_mm:y,gaussian:g,layer_span:span},X,Y) {
  check(g&&interval(g.center_x_mm)&&interval(g.center_y_mm)&&
    Array.isArray(g.radius_mm)&&g.radius_mm.length===2&&
    g.radius_mm.every(v=>Array.isArray(v)?interval(v)&&v[0]>0:Number.isFinite(v)&&v>0)&&Number.isFinite(g.power_W)&&g.power_W>0)
  let registration,transfer
  if(g.reference_offset_mm!==undefined){
    const offset=g.reference_offset_mm
    if(!g.split_sensor||!offset||typeof offset.source!=='string'||!offset.source.trim()||
       !interval(offset.x)||!interval(offset.y))
      throw Error('Require split pickup and sourced x,y offsets in coating mm')
    const prior=[g.center_x_mm,g.center_y_mm],shifts=[offset.x,offset.y]
    const reference=prior.map(([l,h],i)=>[l+shifts[i][0],h+shifts[i][1]])
    check(reference.every(interval))
    transfer={source:offset.source,prior,shifts}
    g={...g,center_x_mm:reference[0],center_y_mm:reference[1]}
  }
  if(g.split_sensor!==undefined){
    const sensor=g.split_sensor
    if(!['x','y'].includes(sensor?.axis))throw Error('Expected x or y split axis')
    const key='center_'+sensor.axis+'_mm'
    const center=register(sensor,g[key],g.radius_mm[sensor.axis==='x'?0:1])
    registration={source:sensor.source,axis:sensor.axis,prior_mm:g[key],center_mm:center}
    g={...g,[key]:center}
  }
  let width_readout
  if(g.slit_sensor!==undefined){
    const sensor=g.slit_sensor
    if(!['x','y'].includes(sensor?.axis))throw Error('Expected x or y slit coordinate')
    const radius_mm=g.radius_mm.slice(),i=sensor.axis==='x'?0:1
    width_readout=measureWidth(sensor,g['center_'+sensor.axis+'_mm'],radius_mm[i])
    if(Array.isArray(radius_mm[i]))radius_mm[i]=width_readout.radius_mm
    g={...g,radius_mm}
  }
  if(transfer){
    const {prior,shifts}=transfer
    const centers=prior.slice()
    const i=registration.axis==='x'?0:1
    const [l,h]=registration.center_mm
    centers[i]=[Math.max(prior[i][0],l-shifts[i][1]),Math.min(prior[i][1],h-shifts[i][0])]
    if(!interval(centers[i]))throw Error('Reference image incompatible with coating coordinates')
    registration={...registration,offset_source:transfer.source,
      reference_prior_mm:registration.prior_mm,reference_center_mm:registration.center_mm,
      prior_mm:prior[i],center_mm:centers[i]}
    g={...g,center_x_mm:centers[0],center_y_mm:centers[1]}
  }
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
      return {...(width_readout?{width_readout}:{}),...(registration?{registration}:{}),...(loads?loads.result():{}),power_W:P,intercepted_W:watts(lo,hi),outside_W:watts(1-hi,1-lo),
        reflected_W:channel(0),transmitted_W:channel(1),absorbed_W:channel(4),
        ...(span?{selected_absorbed_W:channel(5)}:{}),on_passing_area_W:channel(2)}
    }
  }
}
