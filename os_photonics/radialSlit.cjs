'use strict'
// Recover the finite cosine series of the driven far field at Chebyshev
// roots. Integrate each harmonic with uniform electric weight in angle.
module.exports = function radialSlit(angles, half, nodes) {
  if (!Number.isFinite(half) || half < 0 || half > 90 ||
      !angles.every(t => t >= half && t <= 180-half))
    throw Error('Require slit within polar range')
  const rad = Math.PI/180, n = nodes.length
  function expand(key) {
    return nodes.map((_,m) => {
      const x = m*half*rad
      const scale = (m ? 2 : 1)/n * (x ? Math.sin(x)/x : 1)
      return [0,1].map(j => scale*nodes.reduce((sum,row,i) =>
        sum+row[key][j]*Math.cos(m*Math.PI*(i+.5)/n),0))
    })
  }
  const S1 = expand('S1'), S2 = expand('S2')
  function sample(coeff,t) {
    return [0,1].map(j => coeff.reduce((sum,z,m) => sum+z[j]*Math.cos(m*t*rad),0))
  }
  return {half_width_deg:half,cosine:{S1,S2},
    angular:angles.map(t => ({angle_deg:t,S1:sample(S1,t),S2:sample(S2,t)}))}
}
