'use strict'

const lattice = require('./lattice.cjs')
const dot = (a,b) => a.reduce((sum,v,j) => sum+v*b[j],0)
const scale = ([a,b],f) => [a*f,b*f]
const add = ([a,b],[c,d]) => [a+c,b+d]
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const norm = z => dot(z,z)

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

// Unit transverse incident states p, s, +45 degrees and (p+i s)/sqrt(2).
const a = Math.SQRT1_2
const probes = [[[1,0],[0,0]],[[0,0],[1,0]],[[a,0],[a,0]],[[a,0],[0,a]]]
function row([p,s,u,v]) {
  const I = (p+s)/2
  return [I,(p-s)/2,u-I,v-I]
}

function transform(J) {
  const outputs = probes.map(([p,s]) => {
    const [x,y] = J.map(([u,v]) => add(mul(u,p),mul(v,s)))
    const [re,im] = mul([x[0],-x[1]],y)
    return [norm(x)+norm(y),norm(x)-norm(y),2*re,2*im]
  })
  return [0,1,2,3].map(i => row(outputs.map(out => out[i])))
}

module.exports = function vectororders({stokes=[1,0,0,0],...input}) {
  check(Array.isArray(stokes) && stokes.length===4 && stokes.every(Number.isFinite) &&
    stokes[0]===1 && Math.hypot(...stokes.slice(1))<=1+1e-14,'Expected physical [1,Q,U,V]')
  check(input.polarization===undefined && input.refinement===undefined,
    'Use stokes and compare independent vectororders grids')
  const {incident_n:n0=1,substrate_n:ns=1,angle_deg:theta=0,azimuth_deg:az=0} = input
  const phi = (az%360)*Math.PI/180
  const c = Math.cos(phi), s = Math.sin(phi)
  const cosine = Math.cos(theta*Math.PI/180)
  const q0 = n0*cosine
  const run = ([p,t]) => lattice({...input,polarization:[
    add(scale(p,cosine*c),scale(t,-s)),add(scale(p,cosine*s),scale(t,c))]})
  const P = run(probes[0])
  check(!P.warnings.includes('incomplete_order_coverage'),
    'Increase harmonics to include all propagating orders')
  const S = run(probes[1])
  const sources = [P,S,run(probes[2]),run(probes[3])]
  const orders = []
  const totals = {R:0,T:0}
  const closure = [1,0,0,0]
  for (const [i,order] of P.orders.entries()) {
    const [x,y] = order.kxy_over_k0
    const k = Math.hypot(x,y)
    // Choose the local azimuth up to a simultaneous sign of p and s.
    // Keep s aligned with the incident s hemisphere for coplanar orders.
    const sign = x*c+y*s<0 ? -1 : 1
    const cx = k===0 ? c : sign*x/k, cy = k===0 ? s : sign*y/k
    for (const side of ['R','T']) {
      const front = side==='R'
      const q = (front ? order.q_front : order.q_back)[0]
      if (q===0) continue
      const n = front ? n0 : ns
      const z = (front ? -q : q)/n
      const direction = [x/n,y/n,z]
      const p_axis = [cx*z,cy*z,-(cx*x+cy*y)/n]
      const s_axis = [-cy,cx,0]
      const component = front ? 'r_xy' : 't_xy'
      // lattice normalizes the incident tangential E norm. Restore
      // cos(theta) for unit transverse p before outgoing flux scaling.
      function column(data,f) {
        const [ex,ey] = data.orders[i][component]
        const g = f*Math.sqrt(q/q0)
        return [scale(add(scale(ex,cx),scale(ey,cy)),g/z),
          scale(add(scale(ex,-cy),scale(ey,cx)),g)]
      }
      const p = column(P,cosine), t = column(S,1)
      const jones = [[p[0],t[0]],[p[1],t[1]]]
      const mueller = transform(jones)
      const out = mueller.map(a => dot(a,stokes))
      const power = out[0]
      totals[side] += power
      mueller[0].forEach((v,j) => { closure[j] -= v })
      orders.push({m:order.m,n:order.n,side,direction,p_axis,s_axis,
        jones,mueller,stokes:out,power})
    }
  }
  const absorption_rows = P.layer_absorption.map((_,l) =>
    row(sources.map(g => g.layer_absorption[l])))
  for (const r of absorption_rows) r.forEach((v,j) => { closure[j] -= v })
  const layer_absorption = absorption_rows.map(r => dot(r,stokes))
  const A = layer_absorption.reduce((sum,v) => sum+v,0)
  const {R,T} = totals
  const balance_error = 1-R-T-A
  const boundary_residual = Math.max(...sources.map(g => g.boundary_residual))
  check([balance_error,...closure,boundary_residual].every(Number.isFinite),'Nonfinite response')
  return {stokes,R,T,A,orders,layer_absorption,absorption_rows,balance_error,
    balance_row:closure,boundary_residual,incident:{direction:[Math.sin(theta*Math.PI/180)*c,
      Math.sin(theta*Math.PI/180)*s,cosine],p_axis:[cosine*c,cosine*s,-Math.sin(theta*Math.PI/180)],
      s_axis:[-s,c,0]},harmonics:P.harmonics,slices:P.slices,
    layer_slices:P.layer_slices,warnings:P.warnings}
}
