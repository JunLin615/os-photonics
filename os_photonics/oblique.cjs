'use strict';

const Z = [0,0], O = [1,0];
const add = ([a,b],[c,d]) => [a+c,b+d];
const sub = ([a,b],[c,d]) => [a-c,b-d];
const times = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];
const scale = ([a,b],s) => [a*s,b*s];
const abs = z => Math.hypot(...z);
const positive = x => Number.isFinite(x) && x>0;
function reciprocal([a,b]) {
  const n = a*a+b*b;
  if (!positive(n)) throw Error('unresolved division');
  return [a/n,-b/n];
}

const array = (n,fn) => Array.from({length:n},(_,i)=>fn(i));
const matrix = (m,n,fn) => array(m,i=>array(n,j=>fn(i,j)));
const identity = n => matrix(n,n,(i,j)=>i===j?O:Z);
const map = (A,f) => A.map((row,i)=>row.map((z,j)=>f(z,i,j)));
const sum = (A,B) => map(A,(z,i,j)=>add(z,B[i][j]));
const mul = (A,B) => matrix(A.length,B[0].length,(i,j)=>
  A[i].reduce((total,z,k)=>add(total,times(z,B[k][j])),Z));
const norm = A => Math.max(...A.map(row=>row.reduce((s,z)=>s+abs(z),0)));

function shortExp(B) {
  let term=identity(4), out=term;
  for (let j=1;j<=16;j++) {
    term=map(mul(term,B),z=>scale(z,1/j));
    out=sum(out,term);
  }
  return out;
}

function epsilon(n) {
  const z = typeof n==='number' ? [n,0] : n;
  if (!Array.isArray(z) || z.length!==2 || !positive(z[0]) ||
      !Number.isFinite(z[1]) || z[1]<0) throw Error('expected passive layer index');
  return times(z,z);
}

const {resonances}=require('./materials.cjs')

function tensor({oriented_lorentz:L,axis,n_o,n_e,principal_axes:A,principal_n:N,bias_axis:b,n_plus,n_minus,n_parallel},w) {
  const index=require('./materials.cjs').indexAt
  if(L!==undefined) {
    if([axis,n_o,n_e,A,N,b,n_plus,n_minus,n_parallel].some(v=>v!==undefined))
      throw Error('Use only one layer tensor model')
    const terms=resonances(L,w)
    return matrix(3,3,(i,j)=>terms.reduce((z,{a,chi})=>
      add(z,scale(chi,a[i]*a[j])),[i===j?L.epsilon_inf:0,0]))
  }
  if([b,n_plus,n_minus,n_parallel].some(v=>v!==undefined)) {
    if([axis,n_o,n_e,A,N].some(v=>v!==undefined)||!Array.isArray(b)||b.length!==3||
      !b.every(Number.isFinite)||!positive(Math.hypot(...b)))
      throw Error('Supply one finite nonzero bias_axis and three circular/axial indices')
    const a=b.map(v=>v/Math.hypot(...b))
    const [plus,minus,parallel]=[n_plus,n_minus,n_parallel].map(v=>epsilon(index(v,w)))
    const mean=scale(add(plus,minus),.5),split=times(sub(plus,minus),[0,.5])
    // i [a x] has eigenvalue +1 on (u+i v)/sqrt(2), u x v = a.
    return matrix(3,3,(i,j)=>{
      const cross=i===j?0:((i+1)%3===j?-1:1)*a[3-i-j]
      return add(add(i===j?mean:Z,scale(sub(parallel,mean),a[i]*a[j])),scale(split,cross))
    })
  }
  if(A!==undefined||N!==undefined) {
    if([axis,n_o,n_e].some(v=>v!==undefined)||!Array.isArray(A)||A.length!==3||
      !A.every(v=>Array.isArray(v)&&v.length===3&&v.every(Number.isFinite))||
      !Array.isArray(N)||N.length!==3) throw Error('Use exactly three principal axes and indices')
    for(let i=0;i<3;i++) for(let j=0;j<=i;j++) {
      const dot=A[i].reduce((s,x,k)=>s+x*A[j][k],0)
      if(!(Math.abs(dot-(i===j?1:0))<=1e-12)) throw Error('Use orthonormal principal axes')
    }
    const squared=N.map(v=>epsilon(index(v,w)))
    return matrix(3,3,(i,j)=>squared.reduce((s,z,k)=>add(s,scale(z,A[k][i]*A[k][j])),Z))
  }
  if (!Array.isArray(axis) || axis.length!==3 || !axis.every(Number.isFinite) ||
      !positive(Math.hypot(...axis))) throw Error('nonzero finite [x,y,z] axis required');
  const a=axis.map(v=>v/Math.hypot(...axis));
  const ordinary=epsilon(index(n_o,w)), delta=sub(epsilon(index(n_e,w)),ordinary);
  return matrix(3,3,(i,j)=>add(i===j?ordinary:Z,scale(delta,a[i]*a[j])));
}

// Build the absorptive eigenchannels before rotating the tensor.
// A tiny extinction can disappear in an off-diagonal gyrotropic entry.
function channels(layer,w) {
  const index=require('./materials.cjs').indexAt
  const real=a=>a.map(x=>[x,0])
  const channel=(n,u)=>({weight:epsilon(index(n,w))[1],u})
  if(layer.oriented_lorentz)
    return resonances(layer.oriented_lorentz,w).map(({a,chi})=>({weight:chi[1],u:real(a)}))
  if(layer.principal_axes)
    return layer.principal_axes.map((u,j)=>channel(layer.principal_n[j],real(u)))
  const axis=layer.bias_axis??layer.axis
  const unit=v=>v.map(x=>x/Math.hypot(...v))
  const cross=(u,v)=>u.map((_,j)=>u[(j+1)%3]*v[(j+2)%3]-u[(j+2)%3]*v[(j+1)%3])
  const a=unit(axis),u=unit(cross(a,Math.abs(a[0])<.8?[1,0,0]:[0,1,0])),v=cross(a,u)
  if(!layer.bias_axis)return [channel(layer.n_o,real(u)),channel(layer.n_o,real(v)),
                              channel(layer.n_e,real(a))]
  const circular=sign=>u.map((x,j)=>scale([x,sign*v[j]],Math.SQRT1_2))
  return [channel(layer.n_plus,circular(1)),channel(layer.n_minus,circular(-1)),
          channel(layer.n_parallel,real(a))]
}

function generator(layer,s,w) {
  const d=layer.thickness_nm
  if (!Number.isFinite(d) || d<0) throw Error('invalid thickness_nm');
  const e=tensor(layer,w)
  // State [Ex, Ey, Z0 Hy, -Z0 Hx]. Eliminate Ez by Dz/eps0 = -s Z0 Hy.
  const inv=reciprocal(e[2][2]);
  const ez=[e[2][0],e[2][1],[s,0],Z].map(z=>times(z,scale(inv,-1)));
  const dielectric = i => ez.map((z,j)=>add(j<2?e[i][j]:Z,times(e[i][2],z)));
  const D=[
    ez.map((z,j)=>add(j===2?O:Z,scale(z,s))),
    [Z,Z,Z,O],
    dielectric(0),
    dielectric(1).map((z,j)=>j===1?sub(z,[s*s,0]):z)
  ];
  return {G:map(D,z=>times(z,[0,2*Math.PI*d/w])),e,ez};
}

function absorbingExit(n,s) {
  const eps=epsilon(n), x=eps[0]-s*s, y=eps[1]
  if (!positive(y)) throw Error("expected strictly absorbing substrate")
  // Outgoing sqrt(epsilon-s^2), avoiding cancellation on either side of cutoff.
  const big=Math.sqrt((Math.hypot(x,y)+Math.abs(x))/2), small=y/(2*big)
  const q=x>=0?[big,small]:[small,big]
  // epsilon/q = q + s^2/q has manifestly positive real part.
  const p=add(q,scale(reciprocal(q),s*s))
  if (![p[0],q[0],q[1]].every(positive)) throw Error("unresolved absorbing substrate")
  return [[p,Z],[Z,q]]
}

function admittance(n,s) {
  const q2=n*n-s*s;
  if (!Number.isFinite(q2) || Math.abs(q2)<1e-14*n*n) throw Error('unresolved port cutoff');
  const q=q2>0?[Math.sqrt(q2),0]:[0,Math.sqrt(-q2)];
  return [[scale(reciprocal(q),n*n),Z],[Z,q]];
}

function condition(A,inverse) {
  const k=norm(A)*norm(inverse);
  if (!(k<=1e10)) throw Error('ill-conditioned transfer or boundary solve');
  return k;
}

const I=identity(2);
const minus=(A,B)=>map(A,(z,i,j)=>sub(z,B[i][j]));
function inverse2([[a,b],[c,d]]) {
  const detInv=reciprocal(sub(times(a,d),times(b,c)));
  return map([[d,scale(b,-1)],[scale(c,-1),a]],z=>times(z,detInv));
}

// Virtual ports share a real admittance Y, so each artificial interface
// cancels. Propagate the full tangential state only across a short step.
const adjoint=A=>matrix(A[0].length,A.length,(i,j)=>[A[j][i][0],-A[j][i][1]])
const pull=(H,B)=>mul(adjoint(B),mul(H,B))
const zero2=matrix(2,2,()=>Z)
const blocks=(A,B,C,D)=>[...A,...C].map((row,i)=>row.concat([...B,...D][i]))

// Integral quadratic form on [left+,right-]. Eight-point Gauss on
// ||step|| <= 1/2, then transport both inputs through every doubling.
function shortLoss(step,X,{modes,ez,length,w,record}) {
  const projection=modes.map(({weight,u})=>u.map(([a,b])=>scale([a,-b],Math.sqrt(weight))))
  const E=mul(projection,[[O,Z,Z,Z],[Z,O,Z,Z],ez])
  let H=matrix(4,4,()=>Z),J=H
  for(const [x,b] of [[.1834346424956498,.362683783378362],
                      [.525532409916329,.3137066458778873],
                      [.7966664774136267,.2223810344533745],
                      [.9602898564975363,.1012285362903763]]) {
    for(const sign of [-1,1]) {
      const U=shortExp(map(step,z=>scale(z,(1+sign*x)/2)))
      const V=mul(E,mul(U,X))
      if(record)record.locations.push((1+sign*x)/2)
      if(record)record.nodes.push(map(V,z=>scale(z,Math.sqrt(Math.PI*b*length/w))))
      const A=map(mul(adjoint(V),V),z=>scale(z,Math.PI*b*length/w))
      H=sum(H,A)
      J=sum(J,map(A,z=>scale(z,sign*x/2)))
    }
  }
  return [H,J]
}

function scattering(G,Y,diag,loss) {
  const count=Math.max(loss?.record?.count??0,Math.ceil(Math.log2(2*norm(G))));
  if (!(count<=32)) throw Error('unresolved phase scale');
  diag.layer_doublings.push(count);
  const step=map(G,z=>scale(z,2**(-count)));
  const F=shortExp(step);
  const back=shortExp(map(step,z=>scale(z,-1)));
  diag.max_transfer_condition=Math.max(diag.max_transfer_condition,condition(F,back));

  const invY=inverse2(Y);
  const W=matrix(4,4,(i,j)=>i<2?I[i][j%2]:scale(Y[i-2][j%2],j<2?1:-1));
  const V=matrix(4,4,(i,j)=>j<2?scale(I[i%2][j],0.5):scale(invY[i%2][j-2],i<2?0.5:-0.5));
  const M=mul(V,mul(F,W));  // [right+, right-] = M [left+, left-]
  const block=(p,q)=>matrix(2,2,(i,j)=>M[i+p][j+q]);
  const A=block(0,0), B=block(0,2), C=block(2,0), D=block(2,2);
  let tb=inverse2(D);
  diag.max_feedback_condition=Math.max(diag.max_feedback_condition,condition(D,tb));
  let r=map(mul(tb,C),z=>scale(z,-1)), rb=mul(B,tb), t=sum(A,mul(B,r));
  let [form,moment]=!loss?[]:shortLoss(step,mul(W,blocks(I,zero2,r,tb)),
                           {...loss,length:loss.length*2**(-count)})
  for (let j=0;j<count;j++) {
    // Join identical two-ports. P and Q map left and right illumination
    // respectively to the forward wave at their common interface.
    const H=feedback(rb,r,diag);
    const P=mul(H,t), Q=mul(H,mul(rb,tb));
    if(form) {
      const left=blocks(I,zero2,mul(r,P),sum(tb,mul(r,Q)))
      const right=blocks(P,Q,zero2,I)
      if(loss.record)loss.record.maps.push([left,right])
      const L=pull(form,left),R=pull(form,right)
      // Moment measured about center in units of the new segment length.
      moment=sum(map(sum(pull(moment,left),pull(moment,right)),z=>scale(z,.5)),
                 map(minus(R,L),z=>scale(z,.25)))
      form=sum(L,R)
    }
    const nextR=sum(r,mul(tb,mul(r,P)));
    const nextTb=mul(tb,sum(tb,mul(r,Q)));
    rb=sum(rb,mul(t,Q));
    t=mul(t,P);
    r=nextR;
    tb=nextTb;
  }
  return {r,rb,t,tb,form,moment};
}

function feedback(rb,r,diag) {
  const M=minus(I,mul(rb,r)), H=inverse2(M);
  diag.max_feedback_condition=Math.max(diag.max_feedback_condition,condition(M,H));
  return H;
}

function flux(state,incident) {
  return array(2,j=>[0,1].reduce((p,i)=>{
    const [a,b]=state[i][j], [c,d]=state[i+2][j];
    return p+a*c+b*d;
  },0)/incident[j][j][0]);
}

function oblique({wavelength_nm:w, angle_deg:angle=0, incident_n:n=1,
                                   substrate_n:ns, layers=[], excitation},gap,absorbing=false) {
  if (![w,n].every(positive) || (!absorbing&&!positive(ns)) || !Number.isFinite(angle) || Math.abs(angle)>=90 ||
      !Array.isArray(layers)) throw Error('positive wavelength, real positive ports and |angle| < 90 required');
  const s=n*Math.sin(angle*Math.PI/180);
  const incident=admittance(n,s), exit=absorbing?absorbingExit(ns,s):admittance(ns,s);
  const end=sum(incident,exit), inverse=inverse2(end);
  const diagnostics={max_transfer_condition:1,boundary_condition:condition(end,inverse),
    max_feedback_condition:1,layer_doublings:[]};
  const states=layers.map(layer=>generator(layer,s,w))
  const ports=states.map(({G})=>scattering(G,incident,diagnostics));
  const rho=Array(layers.length+1), through=Array(layers.length);
  rho[layers.length]=mul(inverse,minus(incident,exit));
  if(gap!==undefined){
    if(!(Number.isFinite(gap)&&gap>=0&&ns>Math.abs(s)))
      throw Error("Require propagating gap and nonnegative mirror spacing")
    const delta=2*Math.PI*gap*Math.sqrt(ns*ns-s*s)/w
    // PEC through a spacer: Y_load=i Y_exit cot(delta). Multiply
    // numerator and denominator by sin(delta) to include zero spacing.
    rho[layers.length]=matrix(2,2,(i,j)=>{
      if(i!==j)return Z
      const x=incident[i][i][0]*Math.sin(delta), y=exit[i][i][0]*Math.cos(delta)
      return times([x,-y],reciprocal([x,y]))
    })
  }
  // Load each layer with the reflection from everything to its right.
  for (let i=layers.length-1;i>=0;i--) {
    const L=ports[i], load=rho[i+1];
    through[i]=mul(feedback(L.rb,load,diagnostics),L.t);
    rho[i]=sum(L.r,mul(L.tb,mul(load,through[i])));
  }
  if(gap!==undefined)return profile(excitation,{layers,w,incident,states,rho,diagnostics})
  const r=rho[0], R=flux([...r,...mul(incident,r)],incident);
  let f=I;
  const power=[flux([...sum(I,r),...mul(incident,minus(I,r))],incident)];
  for (let i=0;i<layers.length;i++) {
    f=mul(through[i],f);
    const b=mul(rho[i+1],f);
    power.push(flux([...sum(f,b),...mul(incident,minus(f,b))],incident));
  }
  const t=mul(mul(inverse,sum(incident,incident)),f);
  const T=flux([...t,...mul(exit,t)],incident);
  const layer_A=layers.map((_,i)=>power[i].map((p,j)=>p-power[i+1][j]));
  const absorbed=array(2,j=>layer_A.reduce((v,row)=>v+row[j],0));
  const balance_error=R.map((v,j)=>1-v-T[j]-absorbed[j]);
  if (![...balance_error,...T,...R,...t.flat(2),...r.flat(2)].every(Number.isFinite))
    throw Error('unresolved response');
  const out={r,t,R,T,A:absorbed,layer_A,balance_error,diagnostics}
  if(absorbing) {
    out.exit_flux_weights=exit.map((row,i)=>row[i][0])
    out.exit_q=exit[1][1]
  }
  if(excitation!==undefined) out.profile=profile(excitation,{layers,w,incident,states,rho,diagnostics})
  return out
};

// Unit incident normal power. Keep phase between the two incident
// polarization columns throughout the backward and forward sweeps.
const trace=Symbol('common depth steps')
function profile({[trace]:records,source,jones,intervals:N=16,fields=false,integral=false,oscillator_integrals=false},{layers,w,incident,states,rho,diagnostics}) {
  if(typeof oscillator_integrals!=='boolean'||oscillator_integrals&&(!integral||
      !layers.some(l=>l.oriented_lorentz)))throw Error('Oscillator totals require integral and oriented_lorentz')
  if(!(typeof fields==='boolean'&&typeof integral==='boolean'&&typeof source==='string'&&source.trim()&&Array.isArray(jones)&&jones.length===2&&
    jones.every(z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite))&&
    Math.abs(jones.reduce((v,z)=>v+abs(z)**2,0)-1)<=1e-12&&
    Number.isInteger(N)&&N>=4&&N<=256&&N%4===0&&layers.length*N<=4096))
    throw Error('Use labeled unit power p,s, intervals divisible by four, within budget')
  let f=jones.map((z,i)=>[scale(z,1/Math.sqrt(incident[i][i][0]))])
  const power=v=>v.reduce((s,[z],i)=>s+abs(z)**2*incident[i][i][0],0)
  const R=power(mul(rho[0],f))
  let top=0
  const rows=states.map(({G,ez},i)=>{
    const d=layers[i].thickness_nm
    const modes=channels(layers[i],w)
    const separate=oscillator_integrals&&layers[i].oriented_lorentz
    const record=records?.[i]??(separate?{count:0,nodes:[],inputs:[],locations:[],maps:[]}:undefined)
    const step=scattering(map(G,z=>scale(z,1/N)),incident,{...diagnostics,layer_doublings:[]},
      integral?{modes,ez,length:d/N,w,record}:undefined)
    const load=[],forward=[]
    load[N]=rho[i+1]
    for(let j=N-1;j>=0;j--) {
      forward[j]=mul(feedback(step.rb,load[j+1],diagnostics),step.t)
      load[j]=sum(step.r,mul(step.tb,mul(load[j+1],forward[j])))
    }
    const panels=[],moments=[]
    const planes=array(N+1,j=>{
      const left=f
      if(j) f=mul(forward[j-1],f)
      const b=mul(load[j],f),xy=sum(f,b),g=mul(incident,minus(f,b))
      if(j&&integral) {
        const incoming=[...left,...b]
        if(record)record.inputs.push(incoming)
        panels.push(pull(step.form,incoming)[0][0][0])
        moments.push(pull(step.moment,incoming)[0][0][0]*d/N)
      }
      const E=[...xy,...mul([ez],[...xy,...g])]
      let q=0
      const loss_field=[Z,Z,Z],loss_channels=[]
      for(const {weight,u} of modes) {
        const amp=u.reduce((s,[a,b],k)=>add(s,times([a,-b],E[k][0])),Z)
        q+=weight*abs(amp)**2
        if(fields)loss_channels.push(scale(amp,Math.sqrt(weight)))
        if(fields)for(let k=0;k<3;k++)
          loss_field[k]=add(loss_field[k],scale(times(u[k],amp),weight))
      }
      const field=fields?{E:E.flat(),loss_field,loss_channels}:{}
      return {...field,z_nm:top+j*d/N,net:power(f)-power(b),absorption_per_nm:2*Math.PI*q/w}
    })
    top+=d
    const integrate=stride=>planes.reduce((v,p,j)=>j%stride?v:
      v+p.absorption_per_nm*(j===0||j===N?1:(j/stride)%2?4:2),0)*stride*d/(3*N)
    const integrated=integrate(1),A=planes[0].net-planes[N].net
    if(![integrated,A].every(Number.isFinite))throw Error('Unresolved layer profile')
    const total=panels.reduce((a,b)=>a+b,0)
    const centered=panels.reduce((s,a,k)=>s+(moments[k]+a*(k+.5-N/2)*d/N),0)
    if(!Number.isFinite(total)||!Number.isFinite(centered))throw Error('Unresolved integral')
    const resolved=integral?{panel_A:panels,panel_centered_nm:moments,centered_nm:centered,volume_A:total,simpson_error:integrated-total}:{}
    if(separate) {
      // Restrict the loss amplitude matrix before its Gram product.
      // All terms see the same electric field of the complete stack.
      resolved.oscillator_A=modes.map((_,k)=>{
        const one={...record,nodes:record.nodes.map(V=>[V[k]])}
        return module.exports.cross(one,one).reduce((s,[re])=>s+re,0)
      })
      resolved.partition_error=resolved.oscillator_A.reduce((s,v)=>s+v,0)-total
      if(!Number.isFinite(resolved.partition_error))throw Error('Unresolved loss partition')
    }
    return {...resolved,planes,A,integrated,volume_error:integrated-A,depth_change:integrated-integrate(2),
      load_error:norm(minus(load[0],rho[i]))}
  })
  const A=rows.reduce((s,v)=>s+v.A,0),T=power(f)-power(mul(rho.at(-1),f))
  return {source,jones,intervals:N,R,T,A,balance_error:1-R-T-A,layers:rows}
}

module.exports=q=>oblique(q)
// Keep downstream real-port kernels on their original domain.
module.exports.direct=q=>{
  const s=q.substrate_n
  if(s&&typeof s==='object'&&!Array.isArray(s)){
    if(typeof s.source!=='string'||!s.source.trim())throw Error('Supply substrate model provenance')
    const [n,k]=require('./materials.cjs').indexAt(s,q.wavelength_nm)
    if(k===0)return {...oblique({...q,substrate_n:n}),exit_index:[n,k],exit_kind:"lossless"}
    q={...q,substrate_n:[n,k],source:s.source}
  }
  if (!Array.isArray(q.substrate_n)) return oblique(q)
  if (typeof q.source!=="string"||!q.source.trim())
    throw Error("supply provenance for complex substrate index")
  const out=oblique(q,undefined,true)
  return {...out,exit_index:q.substrate_n,substrate_A:out.T,exit_kind:"absorbing_halfspace"}
}
module.exports.terminated=(q,gap)=>{
  if(gap===undefined)throw Error("Missing mirror spacing")
  return oblique(q,gap)
}

// Internal bridge for coherent rays on a common stack and depth grid.
// The modal projection at each node uses the same lab material basis.
module.exports.joint=function(models,gap,max_k=0) {
  const {wavelength_nm:w,incident_n:n,layers,excitation:{intervals:N}}=models[0]
  const counts=layers.map(layer=>Math.max(0,Math.ceil(Math.log2(2*max_k*layer.thickness_nm/N)),...models.map(({angle_deg})=>{
    const s=n*Math.sin(angle_deg*Math.PI/180)
    const {G}=generator(layer,s,w)
    return Math.ceil(Math.log2(2*norm(map(G,z=>scale(z,1/N)))))
  })))
  return models.map(model=>{
    const records=counts.map(count=>({count,locations:[],nodes:[],maps:[],inputs:[]}))
    const out=oblique({...model,excitation:{...model.excitation,[trace]:records}},gap)
    return {records,profile:gap===undefined?out.profile:out}
  })
}

module.exports.cross=function(a,b) {
  const product=(x,y)=>mul(adjoint(x),y)
  const mix=(u,H,v)=>product(u,mul(H,v))
  if(a.maps.length!==b.maps.length)throw Error('Unaligned crystal depth')
  let H=matrix(4,4,()=>Z)
  a.nodes.forEach((V,i)=>{H=sum(H,product(V,b.nodes[i]))})
  a.maps.forEach(([L,R],i)=>{
    const [U,V]=b.maps[i]
    H=sum(mix(L,H,U),mix(R,H,V))
  })
  return a.inputs.map((v,k)=>mix(v,H,b.inputs[k])[0][0])
}

// Surface thermal Green kernel in nm. D=(exp(-kx)-B)/k,
// B=exp(-k(2d-x)) on [0,d]. Transport D directly for small k.
module.exports.weighted=function(a,b,k,top,depth,thickness) {
  const scaled=(A,x)=>map(A,z=>scale(z,x))
  const mix=(u,H,v)=>mul(adjoint(u),mul(H,v))
  const span=d=>-Math.expm1(-2*k*d)/k
  const panel=thickness/a.inputs.length
  let d=panel/2**a.maps.length
  let D=matrix(4,4,()=>Z),B=D
  a.nodes.forEach((V,i)=>{
    const H=mul(adjoint(V),b.nodes[i]),x=d*a.locations[i]
    B=sum(B,scaled(H,Math.exp(-k*(2*d-x))))
    D=sum(D,scaled(H,Math.exp(-k*x)*span(d-x)))
  })
  a.maps.forEach(([L,R],i)=>{
    const [U,V]=b.maps[i],t=Math.exp(-k*d)
    D=sum(mix(L,sum(D,scaled(B,span(d))),U),scaled(mix(R,D,V),t))
    B=sum(scaled(mix(L,B,U),t*t),scaled(mix(R,B,V),t))
    d*=2
  })
  return a.inputs.reduce((z,v,j)=>{
    const start=top+j*panel
    const H=sum(D,scaled(B,span(Math.max(0,depth-start-panel))))
    return add(z,scale(mix(v,H,b.inputs[j])[0][0],Math.exp(-k*start)))
  },Z)
}
