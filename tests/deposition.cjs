'use strict'
const solve=require('../os_photonics/deposition.cjs')
const q=require('../os_photonics/examples.cjs').deposition
const check=v=>{if(!v)throw Error('Growth history mismatch')}
const eq=(a,b)=>check(JSON.stringify(a)===JSON.stringify(b))
const base=solve(q)
eq(base.path.map(p=>p.tick),[75,150,225,300])
eq(base.path.at(-1).possible_ticks_nm,[[296,304]])
eq(solve({...q,frames:q.frames.slice(-1)}).path[0].possible_ticks_nm,[[146,154],[296,304],[446,454]])
const altered=JSON.parse(JSON.stringify(q))
altered.frames.at(-1).observations[1].value=.36
check(solve(altered).holdout_chi2>5000)
eq(solve(altered).path.map(p=>p.tick),base.path.map(p=>p.tick))
check(solve({...q,rate_nm_s:[1.001,1.002]}).status==='no_grid_path')
// Compare every retained thickness to exhaustive paths for three frames.
const frames=[.1,.3,.02].map((value,i)=>({time_s:i+1,observations:[
  {...q.frames[0].observations[0],id:String(i),value,sigma:.1}]}))
const trial=solve({...q,frames,max_tick:8,rate_nm_s:[0,60],quantum_nm:20,delta_chi2:2})
const paths=[]
for(let i=0;i<=3;i++)for(let j=i;j<=i+3;j++)for(let k=j;k<=Math.min(j+3,8);k++) {
  const ticks=[i,j,k]
  const score=ticks.reduce((s,t,l)=>{
    const v=Math.sin(Math.PI*t*20/150)**2
    return s+((9*v/(16+9*v)-frames[l].observations[0].value)/.1)**2
  },0)
  paths.push({ticks,score})
}
const best=Math.min(...paths.map(p=>p.score))
check(Math.abs(best-trial.chi2)<1e-10)
trial.path.forEach(({possible_ticks_nm:b},i)=>{
  for(let j=0;j<=8;j++)check(b.some(([l,h])=>l<=20*j&&20*j<=h)===
    paths.some(p=>p.score<=best+2&&p.ticks[i]===j))
})

// Independent normal-incidence Airy integral for the monotone first branch.
const monitor={"task":"deposition","source":"synthetic monitor","kind":"synthetic","instrument":"ideal","specimen":"air witness","base":{"substrate_n":1,"layers":[]},"layer":{"n":2},"quantum_nm":1,"max_tick":75,"rate_nm_s":[0.5,1.2],"delta_chi2":1,"frames":[{"time_s":30,"observations":[{"id":"0","split":"fit","quantity":"R","value":0.08781409693433817,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}],"window_s":[10,30]}]},{"time_s":60,"observations":[{"id":"1","split":"fit","quantity":"R","value":0.2934895302912123,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}],"window_s":[40,60]},{"id":"end","split":"holdout","quantity":"R","value":0.33721549620917757,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}]}]}]}
function average(a,b) {
  const phase=t=>Math.atan(1.25*Math.tan(Math.PI*t/150))
  return 1-.8*150*(phase(b)-phase(a))/(Math.PI*(b-a))
}
for(const frame of monitor.frames) {
  const obs=frame.observations[0]
  check(Math.abs(obs.value-average(...obs.window_s))<1e-14)
}
let last=Infinity
for(const h of [1,.5,.25]) {
  const result=solve({...monitor,max_tick:75/h,quantum_nm:h})
  eq(result.path.map(r=>r.thickness_nm),[30,60])
  check(result.chi2<last/15&&result.holdout_chi2<1e-15)
  last=result.chi2
}
// Exhaustive two-frame paths for prefix and suffix admissibility.
const gated=solve({...monitor,delta_chi2:100})
const possible=[new Set(),new Set()]
function trapezoid(i,j) {
  const a=i+(j-i)/3
  const points=[a,...Array.from({length:j},(_,k)=>k).filter(k=>k>a),j]
  const table=t=>1-16/(16+9*Math.sin(Math.PI*t/150)**2)
  const at=t=>table(Math.floor(t))+(t%1)*(table(Math.ceil(t))-table(Math.floor(t)))
  return points.slice(1).reduce((s,t,k)=>s+(t-points[k])*(at(t)+at(points[k]))/2,0)/(j-a)
}
for(let i=15;i<=36;i++)for(let j=i+15;j<=i+36;j++) {
  const score=[trapezoid(0,i),trapezoid(i,j)].reduce((s,v,k)=>
    s+((v-monitor.frames[k].observations[0].value)/.001)**2,0)
  if(score<=gated.chi2+100){possible[0].add(i);possible[1].add(j)}
}
gated.path.forEach((row,l)=>{
  for(let j=0;j<=75;j++)check(row.possible_ticks_nm.some(([a,b])=>a<=j&&j<=b)===possible[l].has(j))
})
for(const frame of monitor.frames)delete frame.observations[0].window_s
const wrong=solve({...monitor,max_tick:300,quantum_nm:.25})
check(wrong.path.at(-1).thickness_nm===49.25&&wrong.holdout_chi2>1900)

const variable={"task":"deposition","source":"synthetic monitor","kind":"synthetic","instrument":"ideal","specimen":"air witness","base":{"substrate_n":1,"layers":[]},"layer":{"n":2},"quantum_nm":1,"max_tick":75,"rate_nm_s":[0.5,1.5],"delta_chi2":1,"frames":[{"time_s":60,"observations":[{"id":"1","split":"fit","quantity":"R","value":0.16189742623011072,"sigma":0.0005,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}],"window_s":[0,60]},{"id":"end","split":"holdout","quantity":"R","value":0.33721549620917757,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}]}]}],"rate_model":"tickwise"}
for(const h of [1,.5,.25]) {
  const data={...variable,quantum_nm:h,max_tick:75/h}
  const result=solve(data),row=result.path[0],times=row.profile.seconds_per_tick
  check(Math.abs(times.reduce((x,y)=>x+y,0)-60)<1e-10)
  check(times.every(t=>h/t>=.5-1e-10&&h/t<=1.5+1e-10))
  const R=i=>1-16/(16+9*Math.sin(Math.PI*i*h/150)**2)
  const value=times.reduce((y,t,i)=>y+t*(R(i)+R(i+1))/120,0)
  check(Math.abs(value-variable.frames[0].observations[0].value)<1e-11)
  eq(row.possible_ticks_nm,[[47,h===1?73:73.5]])
  check(result.holdout_chi2>3000&&row.readings[1].supported.closest_abs_z<1e-9)
  eq(solve({...data,rate_model:"constant"}).path[0].possible_ticks_nm,[[60,60]])
}
// Six crossed ticks, exactly three at the slowest rate for an extremum.
// Count every vertex independently, including nonmonotone fringe powers.
const obs=variable.frames[0].observations[0]
const small={...variable,max_tick:6,quantum_nm:30,rate_nm_s:[15,30],delta_chi2:0,
  frames:[{time_s:9,observations:[{...obs,window_s:[0,9],value:.2}]}]}
const conditioned=solve.terminal(small,6)
const vertex=[]
for(let mask=0;mask<64;mask++){
  const t=Array.from({length:6},(_,i)=>1+((mask>>i)&1))
  if(t.reduce((s,x)=>s+x,0)!==9)continue
  const R=i=>1-16/(16+9*Math.sin(Math.PI*i/5)**2)
  vertex.push(t.reduce((s,x,i)=>s+x*(R(i)+R(i+1))/18,0))
}
conditioned.path[0].profile.range.forEach((x,i)=>check(
  Math.abs(x-(i?Math.max(...vertex):Math.min(...vertex)))<1e-12))

const paired={"task":"deposition","source":"synthetic monitor","kind":"synthetic","instrument":"ideal","specimen":"air witness","base":{"substrate_n":1,"layers":[]},"layer":{"n":2},"quantum_nm":1,"max_tick":75,"rate_nm_s":[0.5,1.5],"delta_chi2":1,"frames":[{"time_s":60,"observations":[{"id":"1","split":"fit","quantity":"R","value":0.16189742623011072,"sigma":0.0005,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}],"window_s":[0,60]},{"id":"end","split":"holdout","quantity":"R","value":0.33721549620917757,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}]},{"id":"other","split":"fit","quantity":"R","value":0.22540171584659274,"sigma":0.0005,"samples":[{"angle_deg":0,"wavelength_nm":400,"polarization":"s","weight":1}],"window_s":[0,60]}]}],"rate_model":"tickwise"}
const jointly=solve(paired)
eq(jointly.path[0].possible_ticks_nm,[[53,66]])
const only=paired.frames[0].observations[2]
eq(solve({...paired,frames:[{time_s:60,observations:[only]}]}).path[0].possible_ticks_nm,[[44,75]])
const shared=jointly.path[0].profile
for(const o of paired.frames[0].observations.filter(o=>o.split==="fit")) {
  const R=i=>1-16/(16+9*Math.sin(4*Math.PI*i/o.samples[0].wavelength_nm)**2)
  const y=shared.seconds_per_tick.reduce((s,t,i)=>s+t*(R(i)+R(i+1))/120,0)
  check(Math.abs(y-o.value)<1e-10)
}
// For an exterior observation the optimum is on a segment between two
// feasible vertices. Exhaust all chords without using the support oracle.
const dual=JSON.parse(JSON.stringify(small))
dual.frames[0].observations.push({...only,window_s:[0,9],value:.45})
const answer=solve.terminal(dual,6)
const points=[]
for(let mask=0;mask<64;mask++) {
  const t=Array.from({length:6},(_,i)=>1+((mask>>i)&1))
  if(t.reduce((a,b)=>a+b,0)!==9)continue
  const R=i=>1-16/(16+9*Math.sin(3*Math.PI*i/10)**2)
  const y=t.reduce((s,x,i)=>s+x*(R(i)+R(i+1))/18,0)
  points.push([(vertex[points.length]-.2)/obs.sigma,(y-.45)/only.sigma])
}
let closest=Infinity
for(const [x,y] of points)for(const [u,v] of points){
  const a=u-x,b=v-y
  const z=Math.max(0,Math.min(1,-(x*a+y*b)/(a*a+b*b||1)))
  closest=Math.min(closest,(x+z*a)**2+(y+z*b)**2)
}
check(Math.abs(closest-answer.chi2)<1e-7)
