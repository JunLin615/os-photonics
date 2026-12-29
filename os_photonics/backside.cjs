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
  if(input.layer_absorption!==undefined&&typeof input.layer_absorption!=='boolean')
    throw new RangeError('expected boolean layer_absorption');
  if(input.layer_absorption){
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
  }
  return {...extra,
    method:'wrapped-cauchy-round-trip', R,T,A, front_A, substrate_A, back_A,
    balance_error:1-R-T-A, forwardPower, returningPower,
    single_pass_power:P, feedback_power:norm(g), substrate_angle_deg:inward.angle_deg
  };
};
