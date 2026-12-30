'use strict'
// Recover the finite cosine series of the driven far field at Chebyshev
// roots. Integrate each harmonic with linear electric weight in angle.
module.exports = function radialSlit(angles, half, nodes, slope=0) {
  if (!Number.isFinite(slope)||Math.abs(slope)>1) throw Error("Expected slope in [-1,1]")
  if (!Number.isFinite(half) || half < 0 || half > 90 ||
      !angles.every(t => t >= half && t <= 180-half))
    throw Error('Require slit within polar range')
  const rad = Math.PI/180, n = nodes.length
  function expand(key,odd=false) {
    return nodes.map((_,m) => {
      const x = m*half*rad
      const moment = x<.01 ? x*(1/3-x*x*(1/30-x*x/840)) : (Math.sin(x)/x-Math.cos(x))/x
      const scale = (m ? 2 : 1)/n * (odd ? -slope*moment : x ? Math.sin(x)/x : 1)
      return [0,1].map(j => scale*nodes.reduce((sum,row,i) =>
        sum+row[key][j]*Math.cos(m*Math.PI*(i+.5)/n),0))
    })
  }
  const cosine = {S1:expand('S1'),S2:expand('S2')}
  const sine = slope ? {S1:expand('S1',true),S2:expand('S2',true)} : null
  function sample(key,t) {
    return [0,1].map(j => cosine[key].reduce((sum,z,m) =>
      sum+z[j]*Math.cos(m*t*rad)+(sine?sine[key][m][j]*Math.sin(m*t*rad):0),0))
  }
  return {half_width_deg:half,cosine,...(sine?{sine,slope}:{}),
    angular:angles.map(t => ({angle_deg:t,S1:sample('S1',t),S2:sample('S2',t)}))}
}
