'use strict';

const film = require('./film.cjs');
const add = ([a,b],[c,d]) => [a+c,b+d];
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];
const scale = ([a,b],x) => [a*x,b*x];
const norm = ([a,b]) => a*a+b*b;
const realInner = ([a,b],[c,d]) => a*c+b*d;

// Average over a common random round-trip phase Z with E[Z^m] = coherence^|m|.
// Coatings and matched attenuation are fixed across the phase distribution.
module.exports = input=>backside(input);
module.exports.reflection = input=>backside(input,true);
function backside(input,moments=false) {
  const {wavelength_nm, polarization, angle_deg=0, substrate_thickness_nm:d,
    layers=[], back_layers=[], exit_n=1, alpha_power_m_inv:alpha=0,
    coherence:mu} = input;
  if (!Number.isFinite(d) || d <= 0 || !Number.isFinite(alpha) || alpha < 0 ||
      !Number.isFinite(mu) || mu < 0 || mu > 1) {
    throw new RangeError('require positive substrate thickness, nonnegative power attenuation and coherence in [0,1]');
  }

  const front = film(input);
  const n0 = front.indices[0][0];
  const [ns,k] = front.indices.at(-1);
  const angle = angle_deg * Math.PI / 180;
  const sinS = n0 * Math.sin(angle) / ns;
  if (k !== 0 || Math.abs(sinS) >= 1) {
    throw new RangeError('require real propagating substrate, use alpha_power_m_inv for matched attenuation');
  }
  const cosS = Math.sqrt(1 - sinS*sinS);
  const inward = {wavelength_nm, polarization, incident_n:ns,
    angle_deg:Math.asin(sinS)*180/Math.PI};
  const reverse = film({...inward, layers:[...layers].reverse(), substrate_n:n0});
  const back = film({...inward, layers:back_layers, substrate_n:exit_n});

  const exponent = -alpha * d * 1e-9 / cosS;
  const P = Math.exp(exponent);
  const phi = mu === 0 ? 0 : 4 * Math.PI * ns * cosS * d / wavelength_nm;
  const round = scale([Math.cos(phi),Math.sin(phi)],P);
  const g = mul(reverse.r,mul(back.r,round));
  const denominator = [1 - mu*g[0], -mu*g[1]];
  const D = norm(denominator);
  const gap = 1 - norm(g);
  if (!(D > (32*Number.EPSILON)**2) || (mu < 1 && !(gap > 32*Number.EPSILON))) {
    throw new RangeError('unresolved substrate feedback');
  }

  // E[Z/(1-gZ)] and Var[Z/(1-gZ)] from the geometric path expansion.
  const mean = scale([denominator[0],-denominator[1]],mu/D);
  const variance = mu === 1 ? 0 : (1-mu)*(1+mu) / (gap*D);
  const forwardPower = front.T * (1/D + norm(g)*variance);
  const returningPower = forwardPower * back.R * P*P;
  const firstReturn = mul(front.t,mul(back.r,round));
  const incomingMean = mul(firstReturn,mean);
  const reflectedMean = add(front.r,mul(reverse.t,incomingMean));
  const R = norm(reflectedMean) + norm(mul(reverse.t,firstReturn))*variance;
  if (moments) return {R,prompt:front.r,reflectedMean,g,denominator,
    coefficient:mul(reverse.t,firstReturn),coherence:mu};
  const T = forwardPower * P * back.T;
  const substrate_A = forwardPower * -Math.expm1(exponent) * (1 + P*back.R);
  const back_A = forwardPower * P * back.A;

  // Two coherent illuminations of the front stack. The transmitted wave
  // on the substrate side has a different normal flux per unit tangential E.
  const ratio = polarization === 's'
    ? ns*cosS / (n0*Math.cos(angle))
    : ns*Math.cos(angle) / (n0*cosS);
  const cross = realInner(front.r,mul(reverse.t,incomingMean))
    + ratio * realInner(front.t,mul(reverse.r,incomingMean));
  const front_A = front.A + reverse.A*returningPower - 2*cross;
  const A = front_A + substrate_A + back_A;
  if (![R,T,A,forwardPower,returningPower].every(Number.isFinite)) {
    throw new RangeError('unresolved substrate power');
  }
  const extra={};
  if(input.depth_sections!==undefined&&(typeof input.depth_sections!=='boolean'||
      (input.depth_sections&&input.depth_cells===undefined)))throw Error("depth_sections requires depth_cells");
  if(input.layer_absorption!==undefined&&typeof input.layer_absorption!=='boolean')
    throw new RangeError('expected boolean layer_absorption');
  if(input.layer_absorption||input.depth_cells!==undefined){
    // Mean coherent field plus an uncorrelated reverse illumination.
    const h=polarization==='s'?n0*Math.cos(angle):n0/Math.cos(angle);
    const residualPower=ratio*norm(firstReturn)*variance;
    const front_layers_A=front.fields.map((f,i)=>{
      const b=reverse.fields[layers.length-1-i], q=f.q;
      const n=front.indices[i+1];
      const y=polarization==='s'?q:scale(mul(mul(n,n),[q[0],-q[1]]),1/norm(q));
      function flux(side,other){
        const plus=add(f['forward_'+side],mul(incomingMean,b['backward_'+other]));
        const minus=add(f['backward_'+side],mul(incomingMean,b['forward_'+other]));
        return realInner(add(plus,minus),mul(y,add(plus,scale(minus,-1))))/h;
      }
      return flux('left','right')-flux('right','left')+residualPower*b.A;
    });
    const back_layers_A=back.fields.map(f=>f.A*forwardPower*P);
    const sum=v=>v.reduce((a,b)=>a+b,0);
    const closure=[sum(front_layers_A)-front_A,sum(back_layers_A)-back_A];
    if(!closure.every(Number.isFinite))throw new RangeError('nonfinite layer heat');
    Object.assign(extra,{front_layers_A,back_layers_A,layer_closure:closure});
    if(input.depth_cells!==undefined){
      const count=input.depth_cells;
      if(!Number.isInteger(count)||count<1||count>4096)throw new RangeError("require 1 to 4096 depth cells");
      const total_nm=[...layers,...back_layers].reduce((v,l)=>v+l.thickness_nm,d);
      const dx=total_nm/count, fractions=Array(count).fill(0);
      const elements=[];
      let start=0,moment_nm=0;
      function record(length,power,near){
        elements.push({thickness_nm:length,fraction:power,nodal:[near,power-near]});
        moment_nm+=(total_nm-start-length)*power+length*near;
      }
      function deposit(length,loss,near){
        const end=start+length;
        if(!Number.isFinite(end)||(length>0&&end===start))throw Error("unresolved depth coordinate");
        for(let j=Math.max(0,Math.floor(start/dx));j<count&&j*dx<end;j++){
          const lo=Math.max(0,j*dx-start),hi=Math.min(length,(j+1)*dx-start);
          if(hi>lo){
            const power=loss(lo,hi);
            fractions[j]+=power;
            if(input.depth_sections){
              const p=near?near(lo,hi):0;
              if(!Number.isFinite(p))throw Error("nonfinite section power");
              const element=elements.at(-1);
              (element.sections??=[]).push({range_nm:[lo,hi],nodal:[p,power-p]});
            }
          }
        }
        start=end;
      }
      function face(stack,films,entry,reverseStack){
        stack.fields.forEach((f,i)=>{
          const length=films[i].thickness_nm,q=f.q,n=stack.indices[i+1];
          if(!n[1]||length===0){record(length,0,0);return deposit(length,()=>0);}
          const y=polarization==='s'?q:scale(mul(mul(n,n),[q[0],-q[1]]),1/norm(q));
          const b=reverseStack?.fields[films.length-1-i];
          const phase=x=>{
            const t=2*Math.PI*x/wavelength_nm;
            return scale([Math.cos(q[0]*t),Math.sin(q[0]*t)],Math.exp(-q[1]*t));
          };
          const work=(plus,minus)=>realInner(add(plus,minus),mul(y,add(plus,scale(minus,-1))))/h;
          function combine(left,right,work){
            const u=mul(f.forward_left,left),v=mul(f.backward_right,right);
            if(!b)return entry*work(u,v)/ratio;
            const a=mul(b.backward_right,left),c=mul(b.forward_left,right);
            return work(add(u,mul(incomingMean,a)),add(v,mul(incomingMean,c)))+
              residualPower*work(a,c)/ratio;
          }
          const flux=x=>combine(phase(x),phase(length-x),work);
          // Integrate normal flux analytically. Traveling terms decay
          // exponentially. Mixed terms oscillate about the film center.
          function near(l,r){
            const t=2*Math.PI*(r-l)/wavelength_nm,a=t*q[0],z=t*q[1];
            const decay=z?-Math.expm1(-2*z)/(2*z):1;
            const crossWeight=Math.exp(-z)*(a?Math.sin(a)/a:1);
            const mean=combine(phase(l),phase(length-r),(u,v)=>{
              const direct=work(u,[0,0])+work([0,0],v);
              return decay*direct+crossWeight*(work(u,v)-direct);
            });
            return flux(l)-mean;
          }
          const initial=flux(0);
          record(length,initial-flux(length),near(0,length));
          deposit(length,(l,r)=>flux(l)-flux(r),near);
        });
      }
      face(front,layers,1,reverse);
      function nearSpacer(l,r){
        const tau=-exponent*((r-l)/d);
        const mean=tau?-Math.expm1(-tau)/tau:1;
        const outward=tau<1e-4?tau*(.5+tau*(-1/6+tau/24)):1-mean;
        const inward=tau<1e-4?tau*(.5+tau*(-1/3+tau/8)):mean-Math.exp(-tau);
        return forwardPower*(Math.exp(exponent*(l/d))*outward+back.R*P*Math.exp(exponent*((d-r)/d))*inward);
      }
      record(d,substrate_A,nearSpacer(0,d));
      deposit(d,(l,r)=>forwardPower*(-Math.expm1(exponent*((r-l)/d)))*
        (Math.exp(exponent*(l/d))+back.R*P*Math.exp(exponent*((d-r)/d))),nearSpacer);
      face(back,back_layers,forwardPower*P);
      const error=sum(fractions)-A;
      const midpoint_nm=fractions.reduce((s,v,i)=>s+v*(count-i-.5)*dx,0);
      if(![error,moment_nm,midpoint_nm].every(Number.isFinite))throw Error("nonfinite plate depth loss");
      extra.depth={elements,total_nm,spacing_nm:dx,fractions,closure:error,moment_nm,midpoint_nm};
    }
  }
  return {...extra,
    method:'wrapped-cauchy-round-trip', R,T,A, front_A, substrate_A, back_A,
    balance_error:1-R-T-A, forwardPower, returningPower,
    single_pass_power:P, feedback_power:norm(g), substrate_angle_deg:inward.angle_deg
  };
};
