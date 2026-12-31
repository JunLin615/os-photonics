"use strict";

const label = require("./materials.cjs").label;
const film = require("./film.cjs");
function check(valid, reason) {
  if (!valid) throw new RangeError(reason);
}

// Whiten standardized residuals using a caller-supplied correlation matrix.
// Resolve ids explicitly so that reordering input observations is harmless.
function scoring(rows,spec,withInverse=false) {
  const ids = rows.map(r=>r.id);
  if (spec==null) return residuals=>residuals.length ?
    residuals.reduce((sum,r)=>sum+r.z*r.z,0) : null;
  const {order,matrix} = spec, n = ids.length;
  check(n && Array.isArray(order) && order.length===n && new Set(order).size===n &&
    order.every(id=>ids.includes(id)), "correlation ids must match the split");
  check(Array.isArray(matrix) && matrix.length===n && matrix.every(
    row=>Array.isArray(row) && row.length===n && row.every(Number.isFinite)),
    "invalid correlation dimensions or entries");
  const L = Array.from({length:n},()=>Array(n).fill(0));
  for (let i=0;i<n;i++) {
    check(Math.abs(matrix[i][i]-1)<1e-12, "correlation diagonal must be one");
    for (let j=0;j<=i;j++) {
      check(Math.abs(matrix[i][j]-matrix[j][i])<1e-12, "asymmetric correlation");
      let v = matrix[i][j];
      for (let k=0;k<j;k++) v -= L[i][k]*L[j][k];
      if (i===j) {
        check(v>1e-12,"singular or unresolved correlation");
        L[i][i] = Math.sqrt(v);
      } else {
        L[i][j] = v/L[j][j];
      }
    }
  }
  return residuals=>{
    const z = new Map(residuals.map(r=>[r.id,r.z]));
    const y = order.map(id=>z.get(id));
    for (let i=0;i<n;i++) {
      for (let j=0;j<i;j++) y[i] -= L[i][j]*y[j];
      y[i] /= L[i][i];
    }
    const squared=y.reduce((v,x)=>v+x*x,0);
    if (!withInverse) return squared;
    for (let i=n-1;i>=0;i--) {
      for (let j=i+1;j<n;j++) y[i]-=L[j][i]*y[j];
      y[i]/=L[i][i];
    }
    return {squared, inverse:y};
  };
}

// Minimize zᵀC(t)⁻¹z along a positive definite segment. Its derivative
// is -yᵀ(B-A)y with y=C(t)⁻¹z. A tangent bounds the minimum from below.
function segmentScore(rows,A,B,residuals,bias) {
  const order=rows.map(p=>p.id)
  let lo=0, hi=1, lower=0, upper=Infinity, mixture=null, difference=null
  for (let i=0;i<55;i++) {
    const t=i===0 ? 0 : i===1 ? 1 : (lo+hi)/2
    const matrix=A.map((r,j)=>r.map((a,k)=>(1-t)*a+t*B[j][k]))
    const solve=scoring(rows,{order,matrix},true)
    // For each t, project the pair difference onto the shared offset
    // segment in the whitened metric. The partial derivative in t is
    // still the envelope derivative, including at clipping transitions.
    let d=0, adjusted=residuals
    if (bias) {
      const r=solve(rows.map((p,j)=>({id:p.id,z:bias[j]})))
      const dot=residuals.reduce((v,a,j)=>v+a.z*r.inverse[j],0)
      if (bias.some(x=>x!==0)) {
        check(Number.isFinite(r.squared) && r.squared>0 && Number.isFinite(dot),
          "unresolved systematic direction")
        d=Math.max(-2,Math.min(2,-dot/r.squared))
        adjusted=residuals.map((a,j)=>({id:a.id,z:a.z+d*bias[j]}))
      }
    }
    const {squared,inverse:y}=solve(adjusted)
    const slope=A.reduce((v,r,j)=>v+r.reduce((w,a,k)=>w+y[j]*(a-B[j][k])*y[k],0),0)
    check(Number.isFinite(squared) && Number.isFinite(slope),"unresolved probe segment")
    if (squared<upper) { upper=squared; mixture=t; difference=d }
    lower=Math.max(lower,squared+Math.min((lo-t)*slope,(hi-t)*slope))
    if (slope>=0) hi=t
    else lo=t
    if (Math.sqrt(upper)-Math.sqrt(lower)<=1e-11) break
  }
  return {lower:Math.sqrt(Math.min(lower,upper)),upper:Math.sqrt(upper),mixture,...(bias ? {difference} : {})}
}

// Choose a finite set of follow-up observations by their
// weakest pairwise separation in units of stated instrument uncertainty.
function planProbes(plan,retained,probes,predicted) {
  const {count,max_sets} = plan
  check(Number.isSafeInteger(count) && count>0 && count<=probes.length &&
    Number.isSafeInteger(max_sets) && max_sets>0, "specify probe count and positive set budget")
  check(probes.every(p=>Number.isFinite(p.sigma) && p.sigma>0),
    "every probe requires a positive standard uncertainty")
  let spec=plan.correlation
  let other=plan.correlation_end
  if (other!=null) check(spec!=null,"correlation_end requires a starting correlation")
  let biases
  if (plan.shared_bias!=null) {
    const {order,coefficients}=plan.shared_bias
    check(Array.isArray(order) && order.length===probes.length && new Set(order).size===order.length &&
      probes.every(p=>order.includes(p.id)) && Array.isArray(coefficients) &&
      coefficients.length===order.length && coefficients.every(Number.isFinite),
      "shared bias requires one finite coefficient per probe id")
    biases=probes.map(p=>coefficients[order.indexOf(p.id)]/p.sigma)
    if (spec==null) spec={order,matrix:order.map((_,i)=>order.map((_,j)=>Number(i===j)))}
    if (other==null) other=spec
  }
  let second
  let positions
  if (spec!=null) {
    check(probes.every(p=>typeof p.id==="string" && p.id.trim()),
      "correlated probes require nonempty ids")
    // Validate the entire observation model even when only small subsets
    // will be used. A positive definite minor alone does not suffice.
    scoring(probes,spec)
    const index=new Map(spec.order.map((id,i)=>[id,i]))
    positions=probes.map(p=>index.get(p.id))
    if (other!=null) {
      scoring(probes,other)
      second=probes.map(p=>other.order.indexOf(p.id))
    }
  }
  if (retained.length<2) return {status:"one_candidate",evaluated:0,selected:null}
  let sets=1
  for (let i=1;i<=Math.min(count,probes.length-count);i++) {
    sets=Math.round(sets*(probes.length-i+1)/i)
    if (!Number.isSafeInteger(sets) || sets>max_sets)
      return {status:"over_budget",evaluated:0,selected:null}
  }
  let selected=null, weakest_pair=null, min_separation=-1
  let bestUpper=0, witness=null
  const indices=Array.from({length:count},(_,i)=>i)
  for (let step=0;step<sets;step++) {
    let separation=Infinity, pair=null
    let score, segment, pairUpper=Infinity, limiting=null
    if (positions) {
      // Marginal covariance of this acquisition. Unselected probes
      // supply no conditioning data.
      const rows=indices.map(i=>probes[i])
      const matrix=indices.map(i=>indices.map(j=>spec.matrix[positions[i]][positions[j]]))
      if (second) {
        const end=indices.map(i=>indices.map(j=>other.matrix[second[i]][second[j]]))
        const bias=biases && indices.map(k=>biases[k])
        segment=residuals=>segmentScore(rows,matrix,end,residuals,bias)
      } else score=scoring(rows,{order:rows.map(p=>p.id),matrix})
    }
    for (let i=0;i<retained.length;i++) for (let j=0;j<i;j++) {
      let distance=0
      if (score || segment) {
        const residuals=indices.map(k=>({id:probes[k].id,
          z:(predicted[k][i]-predicted[k][j])/probes[k].sigma}))
        if (segment) {
          const range=segment(residuals)
          distance=range.lower
          if (range.upper<pairUpper) {
            pairUpper=range.upper
            limiting={pair:[retained[j],retained[i]],mixture:range.mixture,upper:pairUpper}
            if (biases) limiting.bias_difference=range.difference
          }
        } else distance=Math.sqrt(score(residuals))
      } else for (const k of indices) distance=Math.hypot(distance,
        (predicted[k][i]-predicted[k][j])/probes[k].sigma)
      check(Number.isFinite(distance),"unresolved probe separation")
      if (distance<separation) {
        separation=distance
        pair=[retained[j],retained[i]]
      }
    }
    if (second) bestUpper=Math.max(bestUpper,pairUpper)
    if (separation>min_separation) {
      witness=limiting
      selected=indices.slice()
      weakest_pair=pair
      min_separation=separation
    }
    let k=count-1
    while (k>=0 && indices[k]===probes.length-count+k) k--
    if (k>=0) {
      indices[k]++
      for (let j=k+1;j<count;j++) indices[j]=indices[j-1]+1
    }
  }
  const bounds=second ? {limiting:witness,optimal_upper:bestUpper} : {}
  return {status:"enumerated",evaluated:sets,selected,weakest_pair,min_separation,...bounds,
    predictions:selected.map(k=>predicted[k])}
}

// Profile one bounded offset using the fit split alone. Keep the entire
// compatible interval for a common-offset validation on held readings.
function biasProfile(rows,correlation,coefficients) {
  if (!rows.length) return null
  const order=rows.map(r=>r.id)
  const spec=correlation ?? {order,matrix:order.map((_,i)=>order.map((_,j)=>Number(i===j)))}
  const solve=scoring(rows,spec,true)
  const b=rows.map(r=>coefficients.get(r.id)/r.sigma)
  const q=solve(rows.map((r,i)=>({id:r.id,z:b[i]})))
  const inverse=new Map(spec.order.map((id,i)=>[id,q.inverse[i]]))
  check(Number.isFinite(q.squared) && (q.squared>0 || b.every(x=>x===0)),
    "unresolved observation bias")
  return residuals=>{
    const slope=residuals.reduce((v,r)=>v+r.z*inverse.get(r.id),0)
    check(Number.isFinite(slope),"unresolved bias slope")
    const best=q.squared ? Math.max(-1,Math.min(1,-slope/q.squared)) : 0
    function cost(u) {
      const value=solve(residuals.map((r,i)=>({id:r.id,z:r.z+u*b[i]}))).squared
      check(Number.isFinite(value),"unresolved bias score")
      return value
    }
    function interval(limit) {
      return [-1,1].map(edge=>{
        if (cost(edge)<=limit) return edge
        let inside=best, outside=edge
        for (let j=0;j<56;j++) {
          const mid=(inside+outside)/2
          if (cost(mid)<=limit) inside=mid
          else outside=mid
        }
        return inside
      })
    }
    return {best,cost,interval}
  }
}

// Enumerate a user-supplied finite design set. No priors or confidence
// levels are attached to the caller's chi-square tolerance.
module.exports = function calibrate({candidates, observations, probes=[],probe_plan,
                                    site_map, delta_chi2, process=[], correlations={}, specimens, observation_bias}, registered) {
  check(Number.isFinite(delta_chi2) && delta_chi2>=0, "invalid delta_chi2");
  check(Array.isArray(observations) && observations.length &&
    Array.isArray(candidates) && candidates.length, "empty observations or designs");
  const sites = registered ?? candidates.map(c=>require("./coating_sites.cjs")(c,site_map));
  const ids = new Set();
  for (const row of observations) {
    check(["fit","holdout"].includes(row.split) && ["measured","synthetic"].includes(row.kind)
      && ["R","T"].includes(row.quantity) && Number.isFinite(row.value)
      && Number.isFinite(row.sigma) && row.sigma>0, "invalid observation");
    for (const key of ["id","source","specimen","instrument"]) {
      check(typeof row[key]==="string" && row[key].trim(), "missing "+key);
    }
    check(!ids.has(row.id), "reused observation id");
    ids.add(row.id);
  }
  check(observations.some(row=>row.split==="fit"), "missing fit data");

  check(Object.keys(correlations).every(k=>["fit","holdout"].includes(k)),
    "correlations must be separate for fit and holdout");
  const scorers = Object.fromEntries(["fit","holdout"].map(split=>[
    split, scoring(observations.filter(r=>r.split===split),correlations[split])
  ]));

  let profiles
  if (observation_bias!=null) {
    const {order,coefficients}=observation_bias
    check(Array.isArray(order) && order.length===ids.size && new Set(order).size===ids.size &&
      order.every(id=>ids.has(id)) && Array.isArray(coefficients) &&
      coefficients.length===order.length && coefficients.every(Number.isFinite),
      "observation bias requires one finite coefficient per observation")
    const byId=new Map(order.map((id,i)=>[id,coefficients[i]]))
    profiles=Object.fromEntries(["fit","holdout"].map(split=>[
      split,biasProfile(observations.filter(r=>r.split===split),correlations[split],byId)
    ]))
  }
  const biasFits=new Map()
  // A witness may carry only some deposition steps, on another
  // substrate and at a different local deposition rate.
  const mappings = new Map();
  if (specimens!==undefined) {
    check(Array.isArray(specimens) && specimens.length,"expected specimen mappings");
    for (const spec of specimens) {
      const {id,source,layers,substrate_n} = spec;
      check([id,source].every(x=>typeof x==="string" && x.trim()) &&
        !mappings.has(id),
        "invalid or duplicate specimen mapping");
      if (spec.use_product===true) {
        check(Object.keys(spec).every(k=>['id','source','use_product','site'].includes(k)),
          'use_product takes the complete candidate without overrides')
        mappings.set(id,spec)
        continue
      }
      check(spec.use_product===undefined && spec.site===undefined && substrate_n!=null && Array.isArray(layers),
        'supply a witness mapping or use_product')
      let last = -1;
      for (const {index,scale} of layers) {
        check(Number.isSafeInteger(index) && index>last && Number.isFinite(scale) && scale>0,
          "expected ordered deposition indices and positive thickness scales");
        last = index;
      }
      mappings.set(id,spec);
    }
  }
  check(mappings.size || !sites[0].models.size,"site_map requires specimen mappings");
  function predict(index, row) {
    let stack=candidates[index]
    if (mappings.size) {
      const spec = mappings.get(row.specimen);
      check(spec,"missing specimen mapping");
      if (spec.use_product) return weightedPower(sites[index].get(spec.site),row)
      const layers = spec.layers.map(({index,scale,witness_n,witness_thickness_nm})=>{
        const layer = stack.layers[index];
        check(layer,"unknown candidate layer");
        if (witness_thickness_nm!==undefined) {
          check(scale===1 && Number.isFinite(witness_thickness_nm) && witness_thickness_nm>=0,
            "absolute witness thickness requires unit scale and nonnegative nm")
        }
        return {...layer,n:witness_n===undefined ? layer.n : witness_n,
          thickness_nm:witness_thickness_nm ?? layer.thickness_nm*scale};
      });
      // A mapped specimen owns its rear optics. Its front deposition
      // subset does not imply that it shares the product substrate.
      stack = {...spec,layers};
    }
    return weightedPower(stack,row);
  }

  const rejected = [], scores = [];
  candidates.forEach((stack,index)=>{
    check(Array.isArray(stack.layers), "expected layers");
    if (process.length) {
      const coating=stack.layers.concat(stack.back_layers??[])
      check(process.length===coating.length, "one constraint per layer");
      const violations = [];
      process.forEach(({min_nm,max_nm,allowed},i)=>{
        check(Number.isFinite(min_nm) && Number.isFinite(max_nm)
          && min_nm>=0 && max_nm>=min_nm && Array.isArray(allowed) && allowed.length
          && allowed.every(v=>typeof v==="string" && v.trim()), "invalid constraint");
        const {thickness_nm:d} = coating[i];
        const material=label(coating[i]);
        if (!allowed.includes(material) || !(d>=min_nm && d<=max_nm)) violations.push(i);
      });
      const site_violations=[]
      for (const [site,local] of sites[index].models) {
        const indices=[]
        local.layers.concat(local.back_layers??[]).forEach(({thickness_nm:d},i)=>{
          if (d<process[i].min_nm || d>process[i].max_nm) indices.push(i)
        })
        if (indices.length) site_violations.push({site,indices})
      }
      if (violations.length || site_violations.length) {
        rejected.push({index,violations,...(sites[index].models.size ? {site_violations} : {})});
        return;
      }
    }
    const residuals = observations.map(row=>{
      const predicted = predict(index,row);
      return {id:row.id,split:row.split,predicted,z:(predicted-row.value)/row.sigma};
    });
    function score(split) {
      const values = residuals.filter(r=>r.split===split);
      return scorers[split](values);
    }
    if (profiles) {
      const fit=profiles.fit(residuals.filter(r=>r.split==="fit"))
      const held=profiles.holdout?.(residuals.filter(r=>r.split==="holdout"))
      biasFits.set(index,{fit,held})
      scores.push({index,residuals,fit_chi2:fit.cost(fit.best),holdout_chi2:held?.cost(fit.best) ?? null,
        bias:{fit_best:fit.best,compatible:null}})
    } else scores.push({index,residuals,fit_chi2:score("fit"),holdout_chi2:score("holdout")});
  });
  // A batch consumer needs the complete rejection ledger even when
  // no candidate reaches optical scoring. Keep standalone behavior.
  if (!scores.length && registered) return {scores,rejected,retained:[],status:"process_rejected"};
  check(scores.length, "no process-compatible candidate");
  scores.sort((a,b)=>a.fit_chi2-b.fit_chi2);
  const retained = scores.filter(s=>s.fit_chi2<=scores[0].fit_chi2+delta_chi2).map(s=>s.index);
  if (profiles) for (const row of scores) {
    if (!retained.includes(row.index)) continue
    const {fit,held}=biasFits.get(row.index)
    const [lo,hi]=fit.interval(scores[0].fit_chi2+delta_chi2)
    row.bias.compatible=[lo,hi]
    if (held) {
      const u=Math.max(lo,Math.min(hi,held.best))
      row.bias.holdout={best:u,min:held.cost(u),max:Math.max(held.cost(lo),held.cost(hi))}
    }
  }
  function range(values) {
    const min = Math.min(...values), max = Math.max(...values);
    return {min,max,span:max-min};
  }
  const predicted = probes.map(row=>retained.map(i=>predict(i,row)));
  const predictions = predicted.map(range);
  const followup = probe_plan===undefined ? {} :
    {probe_plan:planProbes(probe_plan,retained,probes,predicted)};
  const first = candidates[retained[0]].layers;
  const thickness_nm = retained.every(i=>candidates[i].layers.length===first.length)
    ? first.map((_,j)=>range(retained.map(i=>candidates[i].layers[j].thickness_nm))) : null;
  const rear=i=>candidates[i].back_layers??[]
  if (retained.some(i=>candidates[i].substrate_thickness_nm!==undefined)) {
    followup.back_thickness_nm=retained.every(i=>rear(i).length===rear(retained[0]).length)?
      rear(retained[0]).map((_,j)=>range(retained.map(i=>rear(i)[j].thickness_nm))):null
  }
  return {...followup,scores,rejected,retained,thickness_nm,predictions,
    ...(mappings.size ? {specimens,observation_specimens:observations.map(({id,specimen})=>
      ({id,specimen})),probe_specimens:probes.map(p=>p.specimen)} : {})};
};

function weightedPower(stack,row) {
  const {quantity, samples} = row;
  check(["R","T"].includes(quantity) && Array.isArray(samples) && samples.length,
    "expected R or T and instrument samples");
  let weight = 0, value = 0;
  const plate=stack.substrate_thickness_nm!==undefined
  check(plate || ['back_layers','exit_n','coherence','alpha_power_m_inv'].every(k=>stack[k]===undefined),
    'Expected a finite substrate for rear optics')
  const run=plate?require('./backside.cjs'):film
  for (const {weight:w,wavelength_nm,angle_deg,polarization,coherence=stack.coherence} of samples) {
    check(Number.isFinite(w) && w>0 && Number.isFinite(angle_deg), "invalid kernel");
    check(plate||coherence===undefined,'Sample coherence requires a finite substrate')
    const response = run({...stack,wavelength_nm,angle_deg,polarization,coherence});
    value += w*response[quantity];
    weight += w;
  }
  check(Number.isFinite(value/weight), "invalid weighted power");
  return value/weight;
}

module.exports.weightedPower = weightedPower;
