'use strict'
const fit=require('../os_photonics/oscfit.cjs')
const example=require('../os_photonics/examples.cjs').oscfit
const film=require('../os_photonics/film.cjs')
function check(test) { if (!test) throw Error('oscillator regression') }
const a=fit(example)
check(a.status==='accepted' && Math.abs(a.strengths[0]-0.72)<1e-6 &&
  Math.abs(a.strengths[1]-0.04)<1e-6)
const observations=example.observations.map(row=>({...row}))
observations[1].k+=0.01
const b=fit({...example,observations})
check(b.status==='holdout_mismatch' && !b.material &&
  b.strengths.every((f,i)=>f===a.strengths[i]))
const same=example.lines[0]
check(fit({...example,lines:[same,same]}).status==='unresolved_basis')
const device={substrate_n:1.5,layers:[{n:a.material,thickness_nm:100}],polarization:'p',angle_deg:35}
const out=film({...device,wavelength_nm:532})
check(out.A>0 && Math.abs(out.balance_error)<1e-12)
let refused=false
try { film({...device,wavelength_nm:720}) } catch(e) { refused=e instanceof RangeError }
check(refused)
// With n below the fixed background and a line entirely above the
// frequency band, any positive strength worsens both residuals.
const low=fit({...example,lines:[same],observations:observations.map(r=>({...r,n:1.2,k:0}))})
check(low.strengths[0]===0 && low.status==='fit_mismatch')

const searchInput={...example,epsilon_inf:1.86,lines:[{"resonance_nm":332,"gamma_over_omega0":0.065},{"resonance_nm":645,"gamma_over_omega0":0.12}],
  search:{"parameters":[{"field":"epsilon_inf","range":[1.5,2.2]},{"line":0,"field":"resonance_nm","range":[300,390]},{"line":0,"field":"gamma_over_omega0","range":[0.02,0.2]},{"line":1,"field":"resonance_nm","range":[600,690]},{"line":1,"field":"gamma_over_omega0","range":[0.02,0.2]}]}}
const varied=fit(searchInput)
check(varied.status==='accepted'&&Math.abs(varied.epsilon_inf-1.9)<.0001)
check(varied.lines.every((v,i)=>Math.abs(v.resonance_nm-example.lines[i].resonance_nm)<.002))
check(varied.search.history.every((v,i,h)=>!i||v<h[i-1]))
const changed=fit({...searchInput,observations})
check(changed.status==='holdout_mismatch'&&changed.material===null&&
  JSON.stringify(changed.search)===JSON.stringify(varied.search))
const early=fit({...searchInput,search:{...searchInput.search,max_iterations:1}})
check(early.search.status==='iteration_limit'&&early.status==='fit_mismatch')

{
  const input={"task":"oscfit","observable":"projected_epsilon","kind":"synthetic","source":"synthetic two directions","material_id":"biaxial-demo","epsilon_inf":2.25,"max_fit_z":1,"max_holdout_z":1,"lines":[{"axis":[1,1,0],"resonance_nm":550,"gamma_over_omega0":0.1},{"axis":[1,-1,0],"resonance_nm":550,"gamma_over_omega0":0.1}],"observations":[{"wavelength_nm":500,"projection":[1,0,0],"epsilon":[2.0631672597864767,0.0978647686832739],"sigma":[0.0001,0.0001],"split":"fit"},{"wavelength_nm":620,"projection":[0,1,0],"epsilon":[2.450004319972759,0.08327408194225974],"sigma":[0.0001,0.0001],"split":"fit"},{"wavelength_nm":550,"projection":[1,1,0],"epsilon":[2.25,0.7999999999999998],"sigma":[0.0001,0.0001],"split":"fit"},{"wavelength_nm":580,"projection":[1,-1,0],"epsilon":[2.3552598739166153,0.09904985185663784],"sigma":[0.0001,0.0001],"split":"holdout"}]}
  const result=fit(input)
  check(result.status==='accepted'&&result.fit_z<1e-8&&result.holdout_z<1e-8)
  check(Math.abs(result.strengths[0]-.08)<1e-12&&Math.abs(result.strengths[1]-.02)<1e-12)
  const blind=fit({...input,observations:input.observations.filter((_,i)=>i!==2)})
  check(blind.status==='unresolved_basis'&&blind.material===null)
  input.observations[3].epsilon[1]+=.005
  const rejected=fit(input)
  check(rejected.status==='holdout_mismatch'&&rejected.material===null)
  check(rejected.strengths.every((x,i)=>x===result.strengths[i]))
}

// A signed cross term is a projection, not a dissipation eigenvalue.
{
  const q={"task":"oscfit","observable":"projected_epsilon","kind":"synthetic","source":"synthetic two directions","material_id":"biaxial-demo","epsilon_inf":2.25,"max_fit_z":1,"max_holdout_z":1,"lines":[{"axis":[1,1,0],"resonance_nm":550,"gamma_over_omega0":0.1},{"axis":[1,-1,0],"resonance_nm":550,"gamma_over_omega0":0.1}],"observations":[{"wavelength_nm":500,"projection":[1,0,0],"epsilon":[2.0631672597864767,0.0978647686832739],"sigma":[0.0001,0.0001],"split":"fit"},{"wavelength_nm":620,"projection":[0,1,0],"epsilon":[2.450004319972759,0.08327408194225974],"sigma":[0.0001,0.0001],"split":"fit"},{"wavelength_nm":550,"projection":[-1,0,0],"epsilon":[0,-0.3],"sigma":[0.0001,0.0001],"split":"fit","field_axis":[0,1,0]},{"wavelength_nm":580,"projection":[1,-1,0],"epsilon":[2.3552598739166153,0.09904985185663784],"sigma":[0.0001,0.0001],"split":"holdout"}]}
  const first=fit(q)
  check(first.status==='accepted'&&first.component_bounds.status==='bounded')
  const row=q.observations[2]
  ;[row.projection,row.field_axis]=[row.field_axis,row.projection]
  check(fit(q).status==='accepted')
  row.epsilon[1]=.3
  const swapped=fit(q)
  check(swapped.status==='holdout_mismatch'&&Math.abs(swapped.strengths[1]-.08)<1e-10)
  row.field_axis=[1,0,0]
  check(fit(q).status==='accepted')
  row.projection=[1,1,0]
  row.epsilon=[2.25*Math.SQRT1_2,.8*Math.SQRT1_2]
  check(fit(q).status==='accepted')
}
