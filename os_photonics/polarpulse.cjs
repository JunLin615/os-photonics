'use strict'

const solvers = {anisotropic:require('./anisotropic.cjs'),oblique:require('./oblique.cjs')}
const tau = 2*Math.PI, c = 299.792458
const positive = x => Number.isFinite(x) && x>0
const complex = z => Array.isArray(z) && z.length===2 && z.every(Number.isFinite)
const norm = ([a,b]) => a*a+b*b
const scale = ([a,b],s) => [a*s,b*s]
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c]
const add = ([a,b],[c,d]) => [a+c,b+d]
const sub = ([a,b],[c,d]) => [a-c,b-d]
const power = ([x,y]) => norm(x)+norm(y)
const apply = (A,x) => A.map(row => add(mul(row[0],x[0]),mul(row[1],x[1])))
const sum = x => x.reduce((a,b) => a+b,0)

function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

function recover([[a,b],[c,d]],out) {
  const det = sub(mul(a,d),mul(b,c))
  const size = norm(a)+norm(b)+norm(c)+norm(d)
  check(Math.sqrt(norm(det))>1e-10*Math.max(size,Math.sqrt(size)),
    'Cannot back-propagate through an unresolved transmission channel')
  const inverse = scale([det[0],-det[1]],1/norm(det))
  const adj = [[d,scale(b,-1)],[scale(c,-1),a]]
  return apply(adj,out).map(z => mul(z,inverse))
}

module.exports = function polarpulse({solver,stack,omega0_rad_fs,domega_rad_fs,amplitudes,
  gates_fs,layer_gates_fs,substrate_gates_fs,substrate_edges_nm:edges,edge_fraction_limit=1e-4}) {
  check(typeof solver==='string' && Object.hasOwn(solvers,solver) && stack &&
    stack.wavelength_nm===undefined && stack.polarization===undefined && stack.incident===undefined,
    'Choose anisotropic or oblique with a stack without fixed wavelength or polarization')
  const {layers=[],incident_n:n=1,substrate_n:ns=1,angle_deg:angle=0} = stack
  const loaded = solver==='oblique' && typeof ns?.source==='string' && ns.source.trim().length>0
  check(Array.isArray(layers) && layers.length<=16 && [omega0_rad_fs,domega_rad_fs,n,loaded?1:ns]
    .every(positive) && Number.isFinite(angle) && Math.abs(angle)<90,
    'Require up to 16 layers, real constant exterior indices and positive frequencies')
  check(Array.isArray(amplitudes) && amplitudes.length>=3 && amplitudes.length<=1024 &&
    amplitudes.every(bin => Array.isArray(bin) && bin.length===2 && bin.every(complex)) &&
    positive(sum(amplitudes.map(power))),'Expected 3 to 1024 nonempty coherent energy bins')
  check(positive(edge_fraction_limit) && edge_fraction_limit<=1,'Invalid edge_fraction_limit')
  const theta = angle*Math.PI/180
  const q = n*Math.cos(theta), q2 = loaded?1:ns*ns-(n*Math.sin(theta))**2
  check(loaded||q2>1e-14*ns*ns,'Both exterior channels must propagate')
  const qs = Math.sqrt(q2), front = [n*n/q,q], back = loaded?null:[ns*ns/qs,qs]
  if(edges!==undefined)check(loaded&&Array.isArray(edges)&&edges.length>=2&&
    edges.length<=1025&&edges[0]===0&&edges.every((v,i)=>!i||(positive(v)&&v>edges[i-1])),
    'Depth edges require an absorbing load and increasing nm from zero')
  const N = amplitudes.length, center = Math.floor(N/2)
  const period_fs = tau/domega_rad_fs, dt_fs = period_fs/N, period_s = period_fs*1e-15
  check(positive(period_s/N),'Unresolved temporal sampling')
  const time_fs = amplitudes.map((_,j) => (j-center)*dt_fs)
  const spectrum=require('./crystalindices.cjs')(solver,layers)
  const layer_J_m = layers.map(() => 0)
  const normalize = (M,Y) => M.map((row,i) => row.map((z,j) => scale(z,Math.sqrt(Y[i]/front[j]))))
  let previous = 0, recovery_error = 0
  const model = omega => {
    const wavelength_nm = tau*c/omega
    const values = spectrum.resolve(wavelength_nm)
    const index = loaded ? require('./materials.cjs').indexAt(ns,wavelength_nm) : ns
    function suffix(i) {
      const data = (loaded?solvers.oblique.direct:solvers[solver])({wavelength_nm,angle_deg:angle,incident_n:n,
        substrate_n:index,source:ns.source,layers:values.slice(i)})
      return {alpha:loaded?2*omega*data.exit_q[1]/c:undefined,r:normalize(data.r,front),t:normalize(data.t,loaded?data.exit_flux_weights:back)}
    }
    return {wavelength_nm,index,values,suffix,...suffix(0)}
  }
  const cuts=layer_gates_fs===undefined?null:Array.from({length:layers.length+1},()=>[[],[]])
  if(cuts)check(angle===0&&layers.length>0&&N*N*cuts.length<=2e6,
                'Layer gates require normal incidence and a small nonempty stack')
  const bins = amplitudes.map((a,k) => {
    const omega_rad_fs = omega0_rad_fs+(k-center)*domega_rad_fs
    check(Number.isFinite(omega_rad_fs) && omega_rad_fs>previous,
      'Expected increasing positive frequencies')
    previous = omega_rad_fs
    const {wavelength_nm,index,values,suffix,r,t,alpha} = model(omega_rad_fs)
    const out = apply(t,a)
    // At each cut insert a zero-length port identical to the incident
    // medium. Invert its suffix transmission and recover the backward wave.
    const flux = layers.map((_,i) => {
      const section = i===0 ? {r,t} : suffix(i)
      const forward = recover(section.t,out)
      if (i===0 && power(a)>0) {
        const delta = forward.map((v,j) => sub(v,a[j]))
        recovery_error = Math.max(recovery_error,Math.sqrt(power(delta)/power(a)))
      }
      const backward=apply(section.r,forward)
      if(cuts){
        cuts[i][0].push(forward)
        cuts[i][1].push(backward)
      }
      return power(forward)-power(backward)
    })
    if(cuts){
      // Match E,H at the exit to a zero-length section of the real
      // entrance medium. Real exterior transmitted power is already
      // represented by a single forward wave in its own fixed basis.
      const [f,b]=cuts.at(-1)
      if(loaded){
        const E=out.map(z=>scale(z,1/Math.sqrt(index[0])))
        const split=sign=>E.map(z=>scale(mul(z,[n+sign*index[0],sign*index[1]]),.5/Math.sqrt(n)))
        f.push(split(1))
        b.push(split(-1))
      }else{
        f.push(out)
        b.push([[0,0],[0,0]])
      }
    }
    flux.push(power(out))
    const losses = layers.map((_,i) => flux[i]-flux[i+1])
    losses.forEach((v,i) => { layer_J_m[i] += v })
    return {omega_rad_fs,wavelength_nm,r,t,layer_J_m:losses,
      ...(loaded?{substrate_n:index,substrate_J_m:power(out),decay_per_nm:alpha}:{}),
      indices:spectrum.report(values)}
  })

  const warnings = []
  function channel(spectrum,name) {
    const envelope = time_fs.map((_,j) => {
      const out = [[0,0],[0,0]]
      spectrum.forEach((bin,k) => {
        const angle = -tau*(((j-center)*(k-center))%N)/N
        const rotation = [Math.cos(angle),Math.sin(angle)]
        for (let l=0; l<2; l++) out[l] = add(out[l],mul(bin[l],rotation))
      })
      return out.map(z => scale(z,1/Math.sqrt(period_s)))
    })
    const stokes_W_m = envelope.map(([x,y]) => {
      const [u,v] = mul(x,[y[0],-y[1]])
      return [norm(x)+norm(y),norm(x)-norm(y),2*u,2*v]
    })
    const power_W_m = stokes_W_m.map(s => s[0])
    const energy_J_m = sum(spectrum.map(power))
    const integral = sum(power_W_m)*period_s/N
    const width = Math.ceil(N*0.05)
    function edge(values) {
      const total = sum(values)
      return total ? (sum(values.slice(0,width))+sum(values.slice(-width)))/total : null
    }
    const time_edge = edge(power_W_m), frequency_edge = edge(spectrum.map(power))
    if (time_edge>edge_fraction_limit) warnings.push(name+'_time_edge')
    if (frequency_edge>edge_fraction_limit) warnings.push(name+'_spectral_edge')
    const centroid_fs = [0,1].map(i => {
      const values = envelope.map(bin => norm(bin[i]))
      const total = sum(values)
      return total ? sum(values.map((v,j) => v*time_fs[j]))/total : null
    })
    check([energy_J_m,integral,...centroid_fs.filter(x => x!==null)].every(Number.isFinite),
      'Nonfinite pulse synthesis')
    return {...(gates_fs===undefined?{}:{gates:require("./gates.cjs")(spectrum,period_fs,gates_fs,true)}),
      spectrum,envelope,stokes_W_m,power_W_m,energy_J_m,centroid_fs,
      parseval_error_J_m:integral-energy_J_m,time_edge,frequency_edge}
  }
  const incident = channel(amplitudes,'incident')
  const reflected = channel(bins.map((b,i) => apply(b.r,amplitudes[i])),'reflected')
  const transmitted = loaded?null:channel(bins.map((b,i) => apply(b.t,amplitudes[i])),'transmitted')
  const absorbed_J_m = sum(layer_J_m)
  const exitEnergy = loaded?sum(bins.map(b=>b.substrate_J_m)):transmitted.energy_J_m
  const balance_error_J_m = incident.energy_J_m-reflected.energy_J_m-exitEnergy-absorbed_J_m
  const tolerance = incident.energy_J_m*1e-9
  check(Number.isFinite(balance_error_J_m) && Number.isFinite(recovery_error),'Unresolved pulse energy')
  if (recovery_error>1e-8 || Math.abs(balance_error_J_m)>tolerance ||
      layer_J_m.some(v => v < -tolerance)) warnings.push('flux_unresolved')
  // Probe a noncommensurate central frequency to expose some integer
  // wraps that a periodic DFT would place back near the window center.
  const probe = model(omega0_rad_fs+Math.SQRT1_2*domega_rad_fs)
  for (const key of ['r','t']) {
    const initial = bins[center][key].flat(2)
    const shifted = probe[key].flat(2)
    const excursion = Math.hypot(...initial.map((x,i) => x-shifted[i]))
    if (excursion>0.7) warnings.push(key+'_frequency_step')
  }
  let substrate_depth
  if(edges!==undefined){
    // Period integration cancels interference between different bins.
    const slices=edges.slice(1).map((z,i)=>sum(bins.map(b=>
      b.substrate_J_m*Math.exp(-b.decay_per_nm*edges[i])*
      -Math.expm1(-b.decay_per_nm*(z-edges[i])))))
    const tail=sum(bins.map(b=>b.substrate_J_m*Math.exp(-b.decay_per_nm*edges.at(-1))))
    substrate_depth={edges_nm:edges,slices_J_m:slices,tail_J_m:tail,
      closure_J_m:sum(slices)+tail-exitEnergy}
  }
  if(substrate_gates_fs!==undefined){
    check(substrate_depth&&angle===0,'Substrate gates require normal incidence and depth edges')
    substrate_depth.gates=require('./substrategates.cjs')(ns,bins,amplitudes,period_fs,edges,substrate_gates_fs)
  }
  let layer_gates
  if(cuts){
    const integrate=x=>require('./gates.cjs')(x,period_fs,layer_gates_fs,true)
    const flows=cuts.map(([f,b])=>{
      const F=integrate(f),B=integrate(b)
      return F.map((v,i)=>v.energy_J_m-B[i].energy_J_m)
    })
    layer_gates=layer_gates_fs.map((range_fs,k)=>{
      const flux_J_m=flows.map(x=>x[k])
      const net_J_m=layers.map((_,i)=>flux_J_m[i]-flux_J_m[i+1])
      return {range_fs,flux_J_m,net_J_m}
    })
  }
  if (loaded) for(const b of bins) delete b.t
  const planes = [0,layers.reduce((z,l) => z+l.thickness_nm,0)]
  return {period_fs,dt_fs,time_fs,bins,substrate_depth,layer_gates,reference_planes_nm:planes,
    basis:'fixed tangential x,y power waves',v_convention:'p_conj_s',
    ...(loaded?{substrate_source:ns.source,substrate_J_m:exitEnergy}:{}),
    rear_angle_deg:loaded?null:Math.asin(n*Math.sin(theta)/ns)*180/Math.PI,
    ...spectrum.layout,sources:spectrum.materials.map(row=>row.map(m=>m?.source??null)),
    incident,reflected,transmitted,layer_J_m,absorbed_J_m,balance_error_J_m,recovery_error,
    edge_fraction_limit,warnings}
}
