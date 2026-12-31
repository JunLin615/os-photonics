'use strict'

// Matrix-free cubic discrete dipoles. Complex pairs are [re,im].
const add = ([a,b],[c,d]) => [a+c,b+d]
const sub = ([a,b],[c,d]) => [a-c,b-d]
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const scale = ([a,b],s) => [a*s,b*s]
const abs2 = ([a,b]) => a*a+b*b
const phasor = t => [Math.cos(t), Math.sin(t)]
const array = (n,fn) => Array.from({length:n}, (_,i) => fn(i))
const pi = Math.PI

function check(test, message) {
  if (!test) throw new RangeError(message)
}

function epsilon(n) {
  if (Number.isFinite(n)) n = [n,0]
  check(Array.isArray(n) && n.length===2 && n.every(Number.isFinite) &&
    n[0]>0 && n[1]>=0, 'Index must be passive n or [n,k] with n>0 and k>=0')
  return mul(n,n)
}

const vector = v => Array.isArray(v) && v.length===3 && v.every(Number.isFinite)
const dot = (a,b) => a.reduce((sum,x,i) => sum+x*b[i],0)
const projection = (u,v) => u.reduce((sum,x,i) => add(sum,scale(v[i],x)),[0,0])
const norm2 = v => v.reduce((sum,x) => sum+abs2(x),0)
const conj = ([x,y]) => [x,-y]

function incident(direction,polarization) {
  check(vector(direction) && Math.abs(Math.hypot(...direction)-1)<1e-12,
    'Expected a real unit propagation direction')
  check(Array.isArray(polarization) && polarization.length===3, 'Expected electric xyz vector')
  const E = polarization.map(v => {
    if (Number.isFinite(v)) return [v,0]
    check(Array.isArray(v) && v.length===2 && v.every(Number.isFinite),'Invalid complex field')
    return v
  })
  const norm = Math.sqrt(norm2(E))
  check(Number.isFinite(norm) && norm>0, 'Expected nonzero polarization')
  const unit = E.map(x => scale(x,1/norm))
  check(abs2(projection(direction,unit))<1e-24, 'Polarization must be transverse')
  return unit
}

// Gauss-Legendre nodes in mu = cos(theta), including the solid angle
// Jacobian. Newton iteration uses Legendre polynomials by recurrence.
function quadrature(n) {
  return array(n,i => {
    let x = Math.cos(pi*(i+0.75)/(n+0.5))
    for (let j=0; j<30; j++) {
      let P = 1, prev = 0
      for (let l=1; l<=n; l++) {
        const next = ((2*l-1)*x*P-(l-1)*prev)/l
        prev = P
        P = next
      }
      const derivative = n*(prev-x*P)/(1-x*x)
      if (Math.abs(P/derivative)<2e-15) {
        return {mu:x,weight:2/((1-x*x)*derivative**2)}
      }
      x -= P/derivative
    }
    throw new RangeError('Angular quadrature did not converge')
  })
}

function divide(a,b) {
  return scale(mul(a,conj(b)),1/abs2(b))
}

// Interleave six real numbers per site: Ex, Ey, Ez as complex pairs.
function inner(a,b) {
  let x = 0, y = 0
  for (let i=0; i<a.length; i+=2) {
    x += a[i]*b[i]+a[i+1]*b[i+1]
    y += a[i]*b[i+1]-a[i+1]*b[i]
  }
  return [x,y]
}

function axpy(y,[a,b],x) {
  for (let i=0; i<y.length; i+=2) {
    y[i] += a*x[i]-b*x[i+1]
    y[i+1] += b*x[i]+a*x[i+1]
  }
}

function rotate({c,s},a,b) {
  return [add(scale(a,c),mul(s,b)),sub(scale(b,c),mul(conj(s),a))]
}

// Restarted complex GMRES. Reorthogonalize once and use unitary rotations
// on the small Hessenberg system. Only a recomputed residual can pass.
function gmres(apply,b,rtol,max_iterations,restart) {
  const x = b.slice()
  const bnorm = Math.sqrt(inner(b,b)[0])
  if (bnorm===0) return {x,status:'converged',iterations:0,matvecs:0,residual:0,history:[]}
  let iterations = 0, matvecs = 0
  const history = []
  function result(status) {
    return {x,status,iterations,matvecs,residual:history.at(-1).residual,history}
  }
  while (true) {
    const r = b.slice()
    axpy(r,[-1,0],apply(x))
    matvecs++
    const beta = Math.sqrt(inner(r,r)[0])
    check(Number.isFinite(beta),'Nonfinite residual')
    history.push({iterations,residual:beta/bnorm})
    if (beta<=rtol*bnorm) return result('converged')
    if (iterations>=max_iterations) return result('iteration_limit')
    const basis = [r.map(v => v/beta)], rotations = [], columns = []
    const g = [[beta,0]]
    for (let j=0; j<restart && iterations<max_iterations; j++) {
      const v = apply(basis[j])
      iterations++
      matvecs++
      const h = array(j+1,() => [0,0])
      for (let pass=0; pass<2; pass++) {
        for (let i=0; i<=j; i++) {
          const coeff = inner(basis[i],v)
          h[i] = add(h[i],coeff)
          axpy(v,scale(coeff,-1),basis[i])
        }
      }
      const length = Math.sqrt(inner(v,v)[0])
      h.push([length,0])
      for (let i=0; i<j; i++) {
        [h[i],h[i+1]] = rotate(rotations[i],h[i],h[i+1])
      }
      const a = Math.sqrt(abs2(h[j])), total = Math.hypot(a,length)
      if (!(total>0 && Number.isFinite(total))) return result('breakdown')
      const phase = a===0 ? [1,0] : scale(h[j],1/a)
      const rotation = {c:a/total,s:scale(phase,length/total)}
      rotations.push(rotation)
      h[j] = scale(phase,total)
      columns.push(h)
      const pair = rotate(rotation,g[j],[0,0])
      g[j] = pair[0]
      g[j+1] = pair[1]
      if (Math.sqrt(abs2(g[j+1]))<=rtol*bnorm || length===0) break
      basis.push(v.map(t => t/length))
    }
    for (let i=columns.length-1; i>=0; i--) {
      const y = divide(g[i],columns[i][i])
      axpy(x,y,basis[i])
      for (let j=0; j<i; j++) g[j] = sub(g[j],mul(columns[i][j],y))
    }
  }
}

// Apply G(r) = exp(ikr)/r³ [(t²−1+it)I + (3−t²−3it) uuᵀ], t=kr.
// Work in pitch units with moments divided by pitch³. Pair symmetry
// shares the interaction tensor without storing a table of pair blocks.
function operator(sites,kd,diameter,linear,radial,harmonic,cubic,cacheBytes) {
  const cache=new Float64Array(cacheBytes/8)
  let filled=false
  const third=cubic?require('./sphereCubic.cjs')(sites,kd,diameter):null
  const project=harmonic?require("./sphereHarmonic.cjs")(sites,kd,diameter):null
  const extra=radial?require('./sphereRadial.cjs')(sites,kd,diameter):null
  const update=linear?require('./sphereLinear.cjs')(sites,kd,diameter):null
  const p = new Float64Array(6*sites.length)
  // For spherical support, make the real principal-value interaction
  // exact for constant polarization density. Subtract the analytical
  // dyadic integral from the discrete row sum on the LHS. A real symmetric
  // diagonal block leaves radiation reaction and loss accounting intact.
  const correction=sites.map((site,i)=>{
    if (!diameter) return null
    const tensor=array(3,()=>[0,0,0])
    sites.forEach((other,j)=>{
      if (i===j) return
      const u=other.point.map((t,l)=>t-site.point[l])
      const r=Math.hypot(...u)
      const t=kd*r, C=Math.cos(t), S=Math.sin(t)
      const A=(t*t-1)*C-t*S, B=(3-t*t)*C+3*t*S
      for (let a=0;a<3;a++) for (let b=0;b<3;b++)
        tensor[a][b]+=other.fill/site.fill*(B*u[a]*u[b]/(r*r)+A*Number(a===b))/r**3
    })
    // Re scalar convolution inside: 4π/k² [(cos K + K sin K) j0(q) − 1].
    // Apply k² I + Hessian and restore the spherical 4π/3 contact term.
    const R=kd*diameter/2, P=Math.cos(R)+R*Math.sin(R)
    const w=site.point.map(v=>v-(diameter-1)/2)
    const d=Math.hypot(...w), q=kd*d
    const j0=q===0?1:Math.sin(q)/q
    const j1q=q<1e-3?1/3-q*q/30:(j0-Math.cos(q))/(q*q)
    const j2=3*j1q-j0
    const A=P*(j0-j1q)-2/3
    for (let a=0;a<3;a++) for (let b=0;b<3;b++)
      tensor[a][b]-=4*pi/site.fill*(A*Number(a===b)+(d?P*j2*w[a]*w[b]/(d*d):0))
    return tensor
  })
  return (E,source) => {
    const y = E.slice()
    if(source) p.set(source)
    else for (let i=0; i<sites.length; i++) {
      const [a,b] = sites[i].alpha
      for (let l=6*i; l<6*i+6; l+=2) {
        p[l] = a*E[l]-b*E[l+1]
        p[l+1] = a*E[l+1]+b*E[l]
      }
    }
    if(update)update(p,y)
    if(extra)extra(p,y)
    if(project)project(p,y)
    if(third)third(p,y)
    correction.forEach((t,i)=>{
      if (!t) return
      for (let a=0;a<3;a++) for (let b=0;b<3;b++) {
        const j=6*i+2*a, l=6*i+2*b
        y[j]+=t[a][b]*p[l]
        y[j+1]+=t[a][b]*p[l+1]
      }
    })
    const u = [0,0,0]
    let cursor=0
    for (let i=0; i<sites.length; i++) for (let j=0; j<i; j++) {
      let ar,ai,br,bi
      if(filled&&cursor<cache.length){
        for(let l=0;l<3;l++)u[l]=cache[cursor++]
        ar=cache[cursor++];ai=cache[cursor++]
        br=cache[cursor++];bi=cache[cursor++]
      }else{
        for (let l=0; l<3; l++) u[l] = sites[i].point[l]-sites[j].point[l]
        const r = Math.hypot(u[0],u[1],u[2]), t = kd*r
        for (let l=0; l<3; l++) u[l] /= r
        const c = Math.cos(t)/r**3, s = Math.sin(t)/r**3
        ar = c*(t*t-1)-s*t; ai = s*(t*t-1)+c*t
        br = c*(3-t*t)+3*s*t; bi = s*(3-t*t)-3*c*t
        if(cursor<cache.length){
          for(let l=0;l<3;l++)cache[cursor++]=u[l]
          cache[cursor++]=ar;cache[cursor++]=ai
          cache[cursor++]=br;cache[cursor++]=bi
        }
      }
      for (let pass=0; pass<2; pass++) {
        const source = pass===0 ? 6*i : 6*j
        const target = pass===0 ? 6*j : 6*i
        let re = 0, im = 0
        for (let l=0; l<3; l++) {
          re += u[l]*p[source+2*l]
          im += u[l]*p[source+2*l+1]
        }
        for (let l=0; l<3; l++) {
          const x = p[source+2*l], z = p[source+2*l+1]
          y[target+2*l] -= ar*x-ai*z+u[l]*(br*re-bi*im)
          y[target+2*l+1] -= ar*z+ai*x+u[l]*(br*im+bi*re)
        }
      }
    }
    filled=true
    return y
  }
}


// Unit cubes in pitch coordinates. Slice perpendicular to z and integrate
// the exact area of the disk/rectangle overlap in each slice.
function sphereCells({diameter_cells:d,radius_nm,n,center_nm=[0,0,0],order=12,match_sixth=false,match_eighth=false}) {
  check(Number.isInteger(d)&&d>=2&&d<=11&&vector(center_nm)&&
    Number.isFinite(radius_nm)&&radius_nm>0&&Number.isInteger(order)&&order>=2&&order<=48,
    'Expected sphere radius, center, 2 to 11 cells across and order 2 to 48')
  epsilon(n)
  const nodes=quadrature(order), R=d/2, pitch_nm=radius_nm/R
  const cells=[], cache=new Map()
  function fraction(coords) {
    const [x,y,z]=coords
    const closest=coords.map(t=>Math.max(0,t-.5))
    if (dot(closest,closest)>=R*R) return [0,0]
    const farthest=coords.map(t=>t+.5)
    if (dot(farthest,farthest)<=R*R) return [1,z]
    const lo=z-.5, hi=z+.5
    const cuts=[lo,hi]
    for (const u of [0,x-.5,x+.5]) for (const v of [0,y-.5,y+.5]) {
      const root=Math.sqrt(Math.max(0,R*R-u*u-v*v))
      for (const t of [-root,root]) if (lo<t&&t<hi) cuts.push(t)
    }
    cuts.sort((a,b)=>a-b)
    function area(t) {
      const r=Math.sqrt(R*R-t*t)
      const primitive=u=>(u*Math.sqrt(Math.max(0,1-u*u))+Math.asin(u))/2
      function quadrant(u,v) {
        const a=Math.min(1,Math.abs(u)/r), b=Math.min(1,Math.abs(v)/r)
        const c=Math.sqrt(1-b*b)
        return Math.sign(u*v)*(a<=c?a*b:c*b+primitive(a)-primitive(c))
      }
      return r*r*(quadrant(x+.5,y+.5)-quadrant(x-.5,y+.5)
                -quadrant(x+.5,y-.5)+quadrant(x-.5,y-.5))
    }
    let sum=0,moment=0
    for (let i=1;i<cuts.length;i++) {
      const h=(cuts[i]-cuts[i-1])/2, m=cuts[i]-h
      if (h>0) for (const {mu,weight} of nodes) {
        const t=m+h*mu, v=h*weight*area(t)
        sum+=v
        moment+=t*v
      }
    }
    check(sum>0&&sum<=1+1e-6,'Unresolved spherical volume fraction')
    return [Math.min(1,sum),moment/sum]
  }
  const offset=(d-1)/2
  for (let k=0;k<d;k++) for (let j=0;j<d;j++) for (let i=0;i<d;i++) {
    const ijk=[i,j,k]
    const coords=ijk.map(a=>Math.abs(a-offset)).sort((a,b)=>a-b)
    const key=coords.join(',')
    if (!cache.has(key)) {
      const [a,b,c]=coords
      const results=[fraction([b,c,a]),fraction([a,c,b]),fraction([a,b,c])]
      cache.set(key,{fill:results.reduce((s,[v])=>s+v,0)/3,
                     centers:results.map(([,t])=>t)})
    }
    const {fill,centers}=cache.get(key)
    if (fill>0) {
      const point=ijk.map(t=>offset+Math.sign(t-offset)*centers[coords.indexOf(Math.abs(t-offset))])
      cells.push({ijk,n,fill,point})
    }
  }
  const mass=cells.reduce((s,c)=>s+c.fill,0)
  // Match the uniform sphere's second moment without moving a quadrature
  // site past the midpoint between the material centroid and the surface.
  const target=3*R*R*mass/5
  let lo=1,hi=2
  for (let j=0;j<48;j++) {
    const f=(lo+hi)/2
    const second=cells.reduce((s,c)=>{
      const r=Math.hypot(...c.point.map(v=>v-offset))
      return s+c.fill*Math.min(f*r,(R+r)/2)**2
    },0)
    if (second<target) lo=f
    else hi=f
  }
  for (const c of cells) {
    c.centroid=c.point.map(x=>x-offset)
    const r=Math.hypot(...c.centroid)
    const f=r?Math.min(hi,(R+r)/(2*r)):1
    c.point=c.centroid.map(x=>offset+f*x)
    check(f*r<R&&c.point.every((v,i)=>Math.abs(v-c.ijk[i])<.5),'Unresolved sphere quadrature')
  }
  check(typeof match_sixth==='boolean'&&(!match_sixth||d>=6),'Sixth moments require at least six cells across')
  check(typeof match_eighth==='boolean'&&(!match_eighth||(!match_sixth&&d>=6)),
    'Choose one moment rule with at least six cells across')
  const fit=(match_sixth||match_eighth)?require('./sphereRule.cjs')(cells,R,mass,match_eighth):null
  const moment_nm2=cells.reduce((s,c)=>s+c.fill*c.point.reduce(
    (v,t)=>v+(t-offset)**2,0),0)*pitch_nm**2/mass
  const actual=cells.reduce((s,c)=>s+c.fill,0)*pitch_nm**3
  const exact=4*pi*radius_nm**3/3
  check(Number.isFinite(actual)&&actual>0&&Number.isFinite(moment_nm2),'Unresolved sphere volume')
  const origin_nm=center_nm.map(v=>v-offset*pitch_nm)
  return {cells,pitch_nm,origin_nm,geometry:{...(fit?{[match_eighth?'eighth':'sixth']:fit}:{}),diameter_cells:d,order,pitch_nm,center_nm,
    mean_square_radius_nm2:moment_nm2,occupied_nm3:actual,volume_error_nm3:actual-exact}}
}

// Signed first-order residual split in exciting-field coordinates.
// The zero-order field error changes the forcing everywhere, independently
// of the partition used for the discretization residual.
function firstDefect(rows,particles,coefficients,kd,rhs,apply,solve) {
  check(Array.isArray(rows)&&rows.length===particles.length,'Expected one first-order probe per site')
  const byIndex=new Map()
  for(const {ijk,E0,E1,selected} of rows){
    check(vector(ijk)&&ijk.every(Number.isSafeInteger)&&typeof selected==='boolean'&&
      [E0,E1].every(f=>Array.isArray(f)&&f.length===3&&f.every(z=>
        Array.isArray(z)&&z.length===2&&z.every(Number.isFinite))),'Invalid first-order probe')
    byIndex.set(ijk.join(','),{E0,E1,selected})
  }
  const trial=new Float64Array(rhs.length),local=trial.slice(),source=trial.slice()
  const mask=particles.map(({ijk,internal,fill},i)=>{
    const row=byIndex.get(ijk.join(','))
    check(row,'Missing or duplicate first-order probe')
    for(let j=0;j<3;j++){
      const change=mul(coefficients[i][0],row.E0[j])
      trial.set(divide(row.E1[j],internal),6*i+2*j)
      local.set(mul([1/3,-fill*kd**3/(6*pi)],change),6*i+2*j)
      source.set(scale(change,fill/(4*pi)),6*i+2*j)
    }
    return row.selected
  })
  const reference=apply(local,source).map(v=>-v)
  const residual=apply(trial).map((v,j)=>reference[j]-v)
  const result={defect_matvecs:2}
  for(const key of ['background','selected','complement']){
    const part=key==='background'?rhs.map((v,j)=>v-reference[j]):
      residual.map((v,j)=>mask[Math.floor(j/6)]===(key==='selected')?v:0)
    const {x,...report}=solve(part)
    report.rhs_norm=Math.sqrt(inner(part,part)[0])
    if(report.status==='converged'){
      report.delta_E=particles.map(({internal},i)=>array(3,j=>{
        const t=6*i+2*j
        return mul(internal,[x[t],x[t+1]])
      }))
    }
    result[key]=report
  }
  return result
}

// The interaction is complex symmetric in moment coordinates. For
// dJ = Re(g† dP), P = 4π moment_nm3, drive the same system by conj(g).
function indexGradient(rows,particles,cells,moments,solve){
  check(Array.isArray(rows)&&rows.length===particles.length,'Expected one polarization gradient per site')
  const map=new Map()
  for(const {ijk,gradient} of rows){
    check(vector(ijk)&&ijk.every(Number.isSafeInteger)&&Array.isArray(gradient)&&gradient.length===3&&
      gradient.every(z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite)),
      'Invalid polarization gradient')
    map.set(ijk.join(','),gradient)
  }
  const drive=new Float64Array(6*particles.length)
  particles.forEach(({ijk},i)=>{
    const row=map.get(ijk.join(','))
    check(row,'Missing or duplicate gradient site')
    row.forEach((v,j)=>drive.set(conj(v),6*i+2*j))
  })
  const {x,...report}=solve(drive)
  if(report.status==='converged'){
    report.sites=particles.map(({ijk,internal},i)=>{
      const reverse=array(3,j=>mul(internal,[x[6*i+2*j],x[6*i+2*j+1]]))
      const forward=moments[i].material_field
      const n=cells[i].n
      const value=scale(mul(Number.isFinite(n)?[n,0]:n,forward.reduce((s,v,j)=>add(s,mul(v,reverse[j])),[0,0])),
                        2*moments[i].material_volume_nm3)
      check(value.every(Number.isFinite),'Nonfinite index derivative')
      return {ijk,d_real:value[0],d_imag:-value[1]}
    })
  }
  return report
}

// Hold geometry and incidence fixed. In material-field coordinates the
// diagonal is 1+(1-i radiation)(epsilon-1)/3. Its contrast derivative
// and the interaction of the lower-order polarization are both sources.
function indexSeries(request,particles,cells,background,kd,volume,moments,apply,solve) {
  const {order,slopes}=request
  check(Number.isInteger(order)&&order>=1&&order<=8&&Array.isArray(slopes)&&
    slopes.length===particles.length,'Expected orders 1 to 8 and one complex slope per site')
  const map=new Map()
  for(const {ijk,dn} of slopes){
    check(vector(ijk)&&ijk.every(Number.isSafeInteger)&&Array.isArray(dn)&&
      dn.length===2&&dn.every(Number.isFinite),'Expected ijk and complex dn')
    map.set(ijk.join(','),dn)
  }
  const coefficients=cells.map(({ijk,n})=>{
    const g=map.get(ijk.join(','))
    check(g,'Missing or duplicate index slope')
    const base=Number.isFinite(n)?[n,0]:n
    return [scale(mul(base,g),2/background**2),scale(mul(g,g),1/background**2)]
  })
  const fields=[moments.map(v=>v.material_field)]
  const result={status:'converged',terms:[]}
  for(let degree=1;degree<=order;degree++){
    const local=new Float64Array(6*particles.length)
    const source=new Float64Array(local.length)
    particles.forEach(({fill},i)=>{
      const [linear,quadratic]=coefficients[i]
      for(let j=0;j<3;j++){
        let change=mul(linear,fields[degree-1][i][j])
        if(degree>1) change=add(change,mul(quadratic,fields[degree-2][i][j]))
        local.set(mul([1/3,-fill*kd**3/(6*pi)],change),6*i+2*j)
        source.set(scale(change,fill/(4*pi)),6*i+2*j)
      }
    })
    const rhs=apply(local,source).map(x=>-x)
    if(degree===1&&request.first_defect!==undefined){
      result.first_defect=firstDefect(request.first_defect,particles,coefficients,kd,rhs,apply,solve)
    }
    const {x,...report}=solve(rhs)
    const term={degree,...report,source_matvecs:1}
    result.terms.push(term)
    if(report.status!=='converged'){
      result.status=report.status
      break
    }
    term.material_field=[]
    term.moment_nm3=[]
    particles.forEach(({internal,alpha},i)=>{
      const values=array(3,j=>[x[6*i+2*j],x[6*i+2*j+1]])
      term.material_field.push(values.map(v=>mul(internal,v)))
      term.moment_nm3.push(values.map((v,j)=>{
        const offset=6*i+2*j
        return scale(add(mul(alpha,v),[source[offset],source[offset+1]]),volume)
      }))
    })
    fields.push(term.material_field)
  }
  return result
}

module.exports = input=>voxeliter(input)
module.exports.focus = (input,drive,offsets)=>voxeliter(input,drive,offsets)
module.exports.quadrature = quadrature
function voxeliter({
  wavelength_nm,pitch_nm,cells,origin_nm,sphere,counter,force_irradiance_W_m2:I,interaction='pairs',background_n=1,pair_cache_bytes=0,
  index_series,index_gradient,defect_probe,direction=[0,0,1],polarization=[1,0,0],polar_nodes=12,azimuth_nodes=24,fields=false,
  rtol=1e-10,balance_rtol=1e-7,max_iterations=80,restart=12,max_cells=256
},drive,offsets) {
  check(['pairs','fft'].includes(interaction)&&!(interaction==='fft'&&sphere!==undefined),
    'FFT requires explicit cubic cells, use pairs for shifted sphere sites')
  if(index_series!==undefined)check(sphere&&index_series&&!drive,
    'Index expansion requires plane-wave sphere sites')
  if(index_gradient!==undefined)check(sphere&&!drive&&background_n===1,
    'Index gradient requires a plane-wave sphere in vacuum')
  let geometry
  if (sphere!==undefined) {
    check(sphere&&cells===undefined&&pitch_nm===undefined&&origin_nm===undefined,
      'Choose sphere or explicit voxel grid')
    const grid=sphereCells(sphere)
    if(sphere.radial_correction!==undefined){
      const K=2*pi*background_n*sphere.radius_nm/wavelength_nm
      check(typeof sphere.radial_correction==='boolean'&&(!sphere.radial_correction||
        (K>=.05&&K<=4&&sphere.diameter_cells>=4)),
        'Radial correction requires spherical support, d>=4, 0.05 <= kR <= 4')
      grid.geometry.radial_correction=sphere.radial_correction
    }
    if(sphere.harmonic_correction!==undefined){
      check(typeof sphere.harmonic_correction==='boolean'&&(!sphere.harmonic_correction||
        sphere.radial_correction),'Trace-free correction requires radial correction')
      grid.geometry.harmonic_correction=sphere.harmonic_correction
    }
    if(sphere.linear_correction!==undefined){
      check(typeof sphere.linear_correction==='boolean'&&(!sphere.linear_correction||
        (2*pi*background_n*sphere.radius_nm/wavelength_nm<=4)),
        'Linear correction requires spherical support with kR <= 4')
      grid.geometry.linear_correction=sphere.linear_correction
    }
    if(sphere.cubic_correction!==undefined){
      check(typeof sphere.cubic_correction==='boolean'&&(!sphere.cubic_correction||
        (sphere.linear_correction&&(sphere.match_sixth||sphere.match_eighth)&&
         2*pi*background_n*sphere.radius_nm/wavelength_nm>=.25)),
        'Cubic harmonics require linear correction, matched sixth or eighth moments and kR >= 0.25')
      grid.geometry.cubic_correction=sphere.cubic_correction
    }
    cells=grid.cells
    if(sphere.site_indices!==undefined) {
      check(Array.isArray(sphere.site_indices)&&sphere.site_indices.length===cells.length,
        'Require one index per occupied sphere site')
      const updates=new Map()
      for(const {ijk,n} of sphere.site_indices) {
        check(vector(ijk)&&ijk.every(Number.isInteger),'Expected integer ijk')
        epsilon(n)
        updates.set(ijk.join(','),n)
      }
      for(const cell of cells) {
        const key=cell.ijk.join(',')
        check(updates.has(key),'Missing or duplicate sphere site')
        cell.n=updates.get(key)
      }
    }
    pitch_nm=grid.pitch_nm
    origin_nm=grid.origin_nm
    geometry=grid.geometry
  } else if (origin_nm===undefined) origin_nm=[0,0,0]
  check([wavelength_nm,pitch_nm,background_n].every(v => Number.isFinite(v) && v>0),
    'Expected positive lengths and real host index')
  check(Array.isArray(cells) && cells.length>0 && vector(origin_nm),'Expected cells and origin_nm')
  check(Number.isInteger(max_cells) && max_cells>=1 && max_cells<=(interaction==='fft'?8192:1024),'Invalid interaction cell budget')
  check(Number.isInteger(max_iterations) && max_iterations>=0 && max_iterations<=512 &&
    Number.isInteger(restart) && restart>=1 && restart<=64,'Invalid iteration or restart budget')
  check(Number.isFinite(rtol) && rtol>0 && rtol<1 && Number.isFinite(balance_rtol) &&
    balance_rtol>=0,'Invalid residual tolerances')
  check(Number.isInteger(polar_nodes) && polar_nodes>=2 && polar_nodes<=96 &&
    Number.isInteger(azimuth_nodes) && azimuth_nodes>=3 && azimuth_nodes<=192,
    'Expected 2 to 96 polar and 3 to 192 azimuthal nodes')
  check(typeof fields==='boolean','Expected boolean fields')
  const unit = incident(direction,polarization)
  const force=I!==undefined
  if(force||counter!==undefined){
    check(!drive&&background_n===1&&Number.isFinite(I)&&I>0&&cells.length<=512,
      'Plane-wave momentum requires positive irradiance, vacuum and <=512 sites')
    if(counter!==undefined)check(Array.isArray(counter?.amplitude)&&counter.amplitude.length===2&&
      counter.amplitude.every(Number.isFinite)&&Object.keys(counter).length===1,
      'Specify the complex counter amplitude at the origin')
  }
  function waves(r){
    const t=k*dot(direction,r)
    return [phasor(t),counter?mul(counter.amplitude,phasor(-t)):[0,0]]
  }
  const count = cells.length
  check(Number.isSafeInteger(pair_cache_bytes)&&pair_cache_bytes>=0&&
    (!pair_cache_bytes||interaction==='pairs'),'Pair cache requires nonnegative bytes in pair mode')
  const cached=Math.min(count*(count-1)/2,Math.floor(pair_cache_bytes/56))
  const budget = {pair_cache_bytes:56*cached,cells:count,unknowns:3*count,max_cells,max_iterations,restart,rtol,balance_rtol,
    pairs_per_matvec:count*(count-1)/2,basis_bytes:48*count*(restart+1)}
  if (count>max_cells) return {status:'over_budget',budget,iterations:0,matvecs:0,residual:null}

  const k = 2*pi*background_n/wavelength_nm, kd = k*pitch_nm
  const volume = pitch_nm**3
  const rhs = new Float64Array(6*count)
  const used = new Set()
  let max_internal_kd = 0
  const particles = cells.map(({ijk,n},i) => {
    const fill=geometry?cells[i].fill:1
    check(vector(ijk) && ijk.every(Number.isSafeInteger) && !used.has(ijk.join(',')),
      'Expected distinct integer ijk positions')
    used.add(ijk.join(','))
    const point=geometry?cells[i].point:offsets?ijk.map((x,j)=>x+offsets[i][j]/pitch_nm):ijk
    const r = point.map((v,j) => origin_nm[j]+pitch_nm*v)
    const eps = scale(epsilon(n),1/background_n**2)
    max_internal_kd = Math.max(max_internal_kd,kd*Math.sqrt(Math.hypot(...eps)))
    const contrast = sub(eps,[1,0])
    // alpha is the radiation-corrected volume polarizability / pitch³.
    const denom = sub(add(eps,[2,0]),mul([0,fill*kd**3/(2*pi)],contrast))
    const f = 3*fill/(4*pi*abs2(denom))
    const alpha = scale(mul(contrast,conj(denom)),f)
    const loss = 3*eps[1]*f*volume
    const phase=drive?null:add(...waves(r))
    const E=drive?drive(r):unit.map(v=>mul(v,phase))
    E.forEach((z,j) => rhs.set(z,6*i+2*j))
    return {r,ijk,alpha,loss,E,point,fill,internal:geometry?divide([3,0],denom):null,eps}
  })
  if(offsets) particles.forEach(({r},i)=>particles.slice(0,i).forEach(b=>{
    check(Math.max(...r.map((x,j)=>Math.abs(x-b.r[j])))>=pitch_nm*(1-1e-12),
      'Shifted optical cubes overlap')
  }))
  const apply=interaction==='fft'?require('./fftgreen.cjs')(particles,kd,budget):
    operator(particles,kd,geometry?.diameter_cells,geometry?.linear_correction,geometry?.radial_correction,geometry?.harmonic_correction,geometry?.cubic_correction,budget.pair_cache_bytes)
  if(!apply) return {status:'over_budget',budget,iterations:0,matvecs:0,residual:null}
  const {x:solution,...info} = gmres(apply,rhs,rtol,max_iterations,restart)
  const summary = {method:'matrix-free cubic dipoles / restarted GMRES',budget,...info,
    diagnostics:{host_kd:kd,max_internal_kd,volume_nm3:geometry?.occupied_nm3??count*volume}}
  if (interaction==='fft') summary.method='padded FFT cubic dipoles / restarted GMRES'
  if (geometry) {
    summary.method='partial-volume sphere dipoles / restarted GMRES'
    summary.sphere=geometry
  }
  if (info.status!=='converged') return summary
  if (defect_probe!==undefined) {
    check(geometry&&!drive&&Array.isArray(defect_probe)&&defect_probe.length===count,
      'Supply one material field probe per occupied plane-wave sphere cell')
    const trial = new Float64Array(rhs.length)
    const byIndex = new Map()
    for (const {ijk,E,selected} of defect_probe) {
      check(vector(ijk)&&ijk.every(Number.isInteger)&&typeof selected==='boolean'&&
        Array.isArray(E)&&E.length===3&&E.every(z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite)),
        'Expected integer ijk, complex material E and selected flag')
      byIndex.set(ijk.join(','),{E,selected})
    }
    const mask = particles.map(({ijk,internal},i)=>{
      const row=byIndex.get(ijk.join(','))
      check(row,'Missing or duplicate defect site')
      row.E.forEach((v,j)=>trial.set(divide(v,internal),6*i+2*j))
      return row.selected
    })
    // Split the residual BEFORE applying the inverse. A defect on one
    // site can change the field everywhere via multiple scattering.
    const residual = apply(trial).map((v,j)=>rhs[j]-v)
    const probe = {defect_matvecs:1}
    for(const key of ['selected','complement']){
      const local=residual.map((v,j)=>mask[Math.floor(j/6)]===(key==='selected')?v:0)
      const {x,...report}=gmres(apply,local,rtol,max_iterations,restart)
      report.rhs_norm=Math.sqrt(inner(local,local)[0])
      if(report.status==='converged'){
        report.delta_E=particles.map(({internal},i)=>array(3,j=>{
          const t=6*i+2*j
          return mul(internal,[x[t],x[t+1]])
        }))
      }
      probe[key]=report
    }
    summary.defect_probe=probe
  }
  let extinction_nm2 = 0, absorption_nm2 = 0
  let integrated=0, cell_l1_error_nm2=0
  const moments = particles.map(({ijk,r,alpha,E,loss},i) => {
    const exciting = array(3,j => [solution[6*i+2*j],solution[6*i+2*j+1]])
    const moment_nm3 = exciting.map(v => scale(mul(alpha,v),volume))
    const absorbed = 4*pi*k*loss*norm2(exciting)
    absorption_nm2 += absorbed
    E.forEach((e,l) => {
      extinction_nm2 += 4*pi*k*mul(conj(e),moment_nm3[l])[1]
    })
    const out={ijk,center_nm:r,exciting,moment_nm3,absorption_nm2:absorbed}
    if(drive) out.alpha_nm3=scale(alpha,volume)
    if (geometry) {
      const {fill,centroid}=cells[i]
      const inside=exciting.map(z=>mul(particles[i].internal,z))
      const density=k*particles[i].eps[1]*norm2(inside)
      const contribution=density*fill*volume
      integrated+=contribution
      cell_l1_error_nm2+=Math.abs(contribution-absorbed)
      Object.assign(out,{fill_fraction:fill,material_volume_nm3:fill*volume,
        material_centroid_nm:centroid.map((x,j)=>geometry.center_nm[j]+pitch_nm*x),
        material_field:inside,absorption_density_per_nm:density})
    }
    return out
  })

  if (geometry) {
    check(Number.isFinite(cell_l1_error_nm2)&&Number.isFinite(integrated),
      'Unresolved sphere absorption integral')
    Object.assign(geometry,{integrated_absorption_nm2:integrated,
      integration_error_nm2:integrated-absorption_nm2,cell_l1_error_nm2})
  }
  if(index_gradient!==undefined){
    summary.index_gradient=indexGradient(index_gradient,particles,cells,moments,
      b=>gmres(apply,b,rtol,max_iterations,restart))
  }
  if(index_series!==undefined){
    summary.index_series=indexSeries(index_series,particles,cells,background_n,kd,volume,
      moments,apply,b=>gmres(apply,b,rtol,max_iterations,restart))
  }
  const far_field = [],angularFirst=[0,0,0]
  let scattering_nm2 = 0
  for (const {mu,weight} of quadrature(polar_nodes)) {
    const s = Math.sqrt(1-mu*mu)
    for (let j=0; j<azimuth_nodes; j++) {
      const phi = 2*pi*j/azimuth_nodes
      const u = [s*Math.cos(phi),s*Math.sin(phi),mu]
      const sum = array(3,() => [0,0])
      moments.forEach(({moment_nm3},i) => {
        const phase = phasor(-k*dot(u,particles[i].r))
        moment_nm3.forEach((v,l) => { sum[l] = add(sum[l],mul(phase,v)) })
      })
      const along = projection(u,sum)
      const F_nm = sum.map((v,l) => scale(sub(v,scale(along,u[l])),k*k))
      const differential_nm2_sr = norm2(F_nm)
      const weight_sr = weight*2*pi/azimuth_nodes
      scattering_nm2 += differential_nm2_sr*weight_sr
      if(force)for(let l=0;l<3;l++)angularFirst[l]+=u[l]*weight_sr*differential_nm2_sr
      if (fields) far_field.push({direction:u,F_nm,differential_nm2_sr,weight_sr})
    }
  }
  const balance_error_nm2 = extinction_nm2-scattering_nm2-absorption_nm2
  const power_scale = Math.max(Math.abs(extinction_nm2),scattering_nm2+absorption_nm2)
  check(Number.isFinite(balance_error_nm2),'Nonfinite optical power')
  if (Math.abs(balance_error_nm2)>balance_rtol*power_scale) summary.status = 'power_unresolved'
  const result = {...summary,polar_nodes,azimuth_nodes,moments,extinction_nm2,absorption_nm2,
    scattering_nm2,balance_error_nm2}
  if(force&&result.status==='converged'){
    const ext=[0,0]
    for(const {center_nm,moment_nm3} of moments){
      const z=unit.reduce((s,v,j)=>add(s,mul(conj(v),moment_nm3[j])),[0,0])
      waves(center_nm).forEach((v,j)=>ext[j]+=4*pi*k*mul(conj(v),z)[1])
    }
    const exact=require('./dipoleMoment.cjs')(moments,k)
    const factor=I*1e-18/299792458
    const force_N=direction.map((x,j)=>factor*((ext[0]-ext[1])*x-exact[j]))
    const change=factor*Math.hypot(...exact.map((x,j)=>x-angularFirst[j]))
    check([...force_N,...ext,change].every(Number.isFinite),'Unresolved momentum')
    result.momentum={force_N,longitudinal_N:dot(direction,force_N),extinction_by_wave_nm2:ext,
      scattered_first_nm2:exact,angular_first_nm2:angularFirst,recoil_grid_change_N:change}
  }
  if (fields) result.far_field = far_field
  return result
}
