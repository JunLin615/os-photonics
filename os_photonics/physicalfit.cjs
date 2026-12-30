"use strict"
const raw=require("./mueller.cjs")
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0)
const matrix=x=>[0,4,8,12].map(i=>x.slice(i,i+4))
const row=o=>o.response.flatMap(x=>o.incident_W.map(y=>x*y))
function cone([t,...v]){
  const n=Math.hypot(...v)
  if(t>=n)return [t,...v]
  if(t<=-n)return [0,0,0,0]
  return [(n+t)/2,...v.map(x=>x*(n+t)/(2*n))]
}

// Support bounds for one receiver. A,b and radius have a common scale
// giving ||A||<=1. Only the held-out geometry enters c.
function predict(A,b,radius,c,seed,budget,tol,signed=false){
  const norm=x=>Math.sqrt(dot(x,x)),zero=Array(16).fill(0);
  const transpose=v=>zero.map((_,j)=>A.reduce((s,r,i)=>s+r[j]*v[i],0));
  const residual=x=>A.map((r,i)=>dot(r,x)-b[i]);
  const normC=norm(c);
  if(!Number.isFinite(normC)||!(normC>0))throw Error("Unresolved receiver");
  function side(sign){
    const cost=c.map(v=>sign*v/normC);
    let x=seed,v=b.map(()=>0),u=[0,0,0,0],best=dot(cost,seed),witness=seed,upper=Infinity;
    function direction(){
      const adj=transpose(v);
      return cost.map((z,i)=>z-adj[i]-(u[i]??0));
    }
    let steps=0;
    for(;steps<budget;steps++){
      const d=direction();
      if(steps%8===0||steps===budget-1){
        const top=raw.diagnose(matrix(d),0).coherency_eigenvalues[0];
        upper=Math.min(upper,dot(b,v)+radius*norm(v)+u[0]+4*Math.max(0,top));
        const scale=Math.max(1,x[0]+Math.hypot(...x.slice(1,4)));
        const y=x.map(z=>z/scale);
        if(dot(cost,y)>best){
          // The seed and y are physical. Move along the segment up to
          // the fitting ball without changing the original observations.
          let lo=0,hi=1;
          const r=residual(seed),s=residual(y);
          if(norm(s)<=radius)lo=1;
          else for(let k=0;k<44;k++){
            const m=(lo+hi)/2;
            if(norm(r.map((z,i)=>z+m*(s[i]-z)))<=radius)lo=m;
            else hi=m;
          }
          const z=seed.map((a,i)=>a+lo*(y[i]-a));
          if(dot(cost,z)>best){witness=z;best=dot(cost,z)}
        }
        if(upper-best<=tol)break;
      }
      const next=raw.project(x.map((a,i)=>a+.65*d[i]));
      const extrap=next.map((a,i)=>2*a-x[i]);
      const e=residual(extrap);
      const temp=v.map((a,i)=>a+.65*e[i]);
      const factor=Math.max(0,1-.65*radius/(norm(temp)||1));
      v=temp.map(z=>z*factor);
      u=cone(u.map((a,i)=>a+.65*(extrap[i]-Number(i===0))));
      x=next;
    }
    if(!Number.isFinite(upper+best)||upper<best-1e-8||norm(residual(witness))>radius+1e-10||
       raw.diagnose(matrix(witness),1e-10).status!=="physical")
      throw Error("Unresolved physical receiver support");
    return {steps,outer_W:sign*normC*(Math.max(upper,best)+1e-10),
      feasible_W:sign*normC*best,witness:matrix(witness),gap_W:normC*Math.max(0,upper-best)};
  }
  const lower=side(-1),upper=side(1);
  return {status:"bounded",lower,upper,range_W:[signed?lower.outer_W:Math.max(0,lower.outer_W),upper.outer_W],
          feasible_W:[lower.feasible_W,upper.feasible_W]};
}

function validatePort(o){
  const finite=v=>Array.isArray(v)&&v.length===4&&v.every(Number.isFinite);
  const a=o?.response,s=o?.incident_W;
  if(typeof o?.id!=="string"||!o.id.trim()||!finite(a)||!finite(s)||
     s[0]<=0||Math.hypot(...s.slice(1))>s[0]*(1+1e-14)||
     a[0]<=0||Math.hypot(...a.slice(1))>a[0]*(1+1e-14)||
     a[0]+Math.hypot(...a.slice(1))>1+1e-14)
    throw Error("Specify a physical analyzer and input for each prospective port")
}

// For any future reading y=control+e the prediction error relative
// to gain*y is target-gain*control-gain*e. Its range can be bounded
// before observing y. The gain is a declared design choice.
function controlPlan(q,target,prediction,solve){
  const probe=q.control
  validatePort(probe)
  const {gain,error_W}=probe
  if(probe.id===target.id||typeof probe.source!=="string"||!probe.source.trim()||
     !Number.isFinite(gain)||!Number.isFinite(error_W)||error_W<0||probe.power_W!==undefined)
    throw Error("Specify an independent planned control, gain and absolute power error")
  const a=row(target),d=row(probe)
  const residual=a.map((x,i)=>x-gain*d[i])
  const result=residual.every(x=>x===0)?{range_W:[0,0]}:solve(residual,true)
  // A passive analyzed output is a positive Stokes functional bounded
  // by the analyzer's maximum throughput. Its contrast is at most
  // half that throughput. A physical angle error rotates Q,U twice.
  const angle=probe.generator_angle_error_deg===undefined?0:probe.generator_angle_error_deg
  if(!Number.isFinite(angle)||angle<0||angle>90)throw Error("Generator angle bound must be in [0,90] deg")
  const [,Q,U]=probe.incident_W
  const throughput=probe.response[0]+Math.hypot(...probe.response.slice(1))
  const angle_error_W=throughput*Math.hypot(Q,U)*Math.sin(angle*Math.PI/180)
  const slack=Math.abs(gain)*(error_W+angle_error_W)
  if(!Number.isFinite(slack))throw Error("Unresolved control error")
  const [l,h]=result.range_W
  const [before,after]=prediction.range_W
  const width=Math.min(after-before,h-l+2*slack)
  const readings=[prediction.lower,prediction.upper].map(o=>dot(d,o.witness.flat()))
  const ambiguous=Math.abs(readings[0]-readings[1])<=2*error_W
  return {id:probe.id,gain,error_W,generator_angle_error_deg:angle,angle_error_W,source:probe.source,
    offset_W:[l-slack,h+slack],maximum_width_W:width,
    witness_readings_W:readings,witness_overlap:ambiguous,
    unresolved_width_W:ambiguous?prediction.upper.feasible_W-prediction.lower.feasible_W:0}
}

module.exports=function physicalfit(q){
  const {observations,max_steps=2000,chi2_gap=.001}=q
  if(!(Number.isInteger(max_steps)&&max_steps>0&&max_steps<=10000&&
    Number.isFinite(chi2_gap)&&chi2_gap>0))throw Error("Invalid optimization budget")
  if(!Array.isArray(observations)||observations.length>4096)throw Error("Use up to 4096 readings")
  const original=raw(q)
  const requested=q.predict_id!==undefined||q.receiver!==undefined;
  if(q.receiver!==undefined){
    validatePort(q.receiver)
    if(q.predict_id!==undefined||q.receiver.power_W!==undefined)throw Error("Specify prospective geometry without a measured value")
  }
  if(q.control!==undefined&&!requested)throw Error("Select a target for the planned control")
  const receiver=q.receiver??observations.find(o=>o.id===q.predict_id&&o.split==="holdout")
  if(requested&&(!receiver||q.fit_radius===undefined||observations.length*max_steps>500000))
    throw Error("Supply fit_radius and a receiver or held-out predict_id within the prediction budget")
  if(!requested&&!original.matrix)return {original,status:"rank_deficient"}
  const fit=observations.filter(o=>o.split==="fit")
  const A=fit.map(o=>row(o).map(x=>x/o.sigma_W)),b=fit.map(o=>o.power_W/o.sigma_W)
  const zero=Array(16).fill(0)
  const G=zero.map((_,i)=>zero.map((_,j)=>A.reduce((s,v)=>s+v[i]*v[j],0)))
  const rhs=zero.map((_,i)=>A.reduce((s,v,j)=>s+v[i]*b[j],0))
  const L=Math.max(...G.map(r=>r.reduce((s,v)=>s+Math.abs(v),0)))
  if(!(L>0&&Number.isFinite(L)))throw Error("Unresolved weights")
  const grad=x=>G.map((r,i)=>(dot(r,x)-rhs[i])/L)
  const plus=(g,u)=>g.map((v,i)=>v+(u[i]??0))
  let x=original.matrix?raw.project(original.matrix.flat()):zero,u=[0,0,0,0]
  let lower=0,best=null,steps=0
  function assess(){
    // PSD projection followed by positive scaling gives a feasible
    // witness even before primal-dual convergence.
    const y=x.map(v=>v/Math.max(1,x[0]+Math.hypot(...x.slice(1,4))))
    const cost=A.reduce((s,r,i)=>s+(dot(r,y)-b[i])**2,0)
    if(!best||cost<best.cost)best={cost,y}
    const g=grad(y)
    const min=raw.diagnose(matrix(plus(g,u)),1e-12).coherency_eigenvalues[3]
    const minorant=cost+2*L*(Math.min(0,4*min)-dot(g,y)-u[0])
    lower=Math.max(lower,minorant)
    return best.cost-lower<=chi2_gap
  }
  // Forward-backward primal-dual splitting. Dual cone multiplier on
  // M00 + norm(M01:M03) <= 1. The row selector has norm one.
  if(!assess())for(let i=1;i<=max_steps;i++){
    const z=plus(grad(x),u)
    const next=raw.project(x.map((v,j)=>v-.9*z[j]))
    u=cone(u.map((v,j)=>v+.5*(2*next[j]-x[j]-Number(j===0))))
    x=next;steps=i
    if((i%10===0||i===max_steps)&&assess())break
  }
  const M=matrix(best.y),physics=raw.diagnose(M,1e-10)
  const residuals=observations.map(o=>{
    const predicted_W=dot(row(o),best.y)
    return {id:o.id,split:o.split,predicted_W,z:(predicted_W-o.power_W)/o.sigma_W}
  })
  const held=residuals.filter(v=>v.split==="holdout")
  const holdout_chi2=held.length?held.reduce((s,v)=>s+v.z*v.z,0):null
  const gap=best.cost-lower
  if(![gap,best.cost,holdout_chi2??0].every(Number.isFinite)||physics.status!=="physical"||
     gap< -1e-8*Math.max(1,best.cost))throw Error("Numerically unresolved passive estimate")
  let prediction;
  if(requested){
    const s=Math.sqrt(L);
    const solve=(c,signed=false)=>predict(A.map(r=>r.map(v=>v/s)),b.map(v=>v/s),q.fit_radius/s,
                                           c,best.y,max_steps,1e-7,signed)
    prediction=lower>q.fit_radius**2+1e-9?{status:"incompatible"}:
      best.cost>q.fit_radius**2?{status:"unresolved"}:
      solve(row(receiver));
    if(prediction.status==="bounded"&&q.control!==undefined)
      prediction.control=controlPlan(q,receiver,prediction,solve);
    prediction.id=receiver.id;
    if(!original.matrix)return {original,status:"rank_deficient",prediction};
  }
  return {original,...(requested?{prediction}:{}),status:gap<=chi2_gap?"bounded":"budget",steps,matrix:M,physics,
    fit_chi2:best.cost,lower_chi2:Math.min(lower,best.cost),
    excess_chi2:best.cost-original.fit_chi2,holdout_chi2,residuals}
}
