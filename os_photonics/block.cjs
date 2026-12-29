'use strict'

const sub = ([a,b], [c,d]) => [a-c, b-d]
const mul = ([a,b], [c,d]) => [a*c-b*d, a*d+b*c]
const scale = ([a,b], x) => [a*x, b*x]
const abs2 = ([a,b]) => a*a+b*b

// Reduce an augmented block [D | I | b] to [I | inverse(D) | inverse(D)b].
function reduce(rows) {
  const n = rows.length
  for (let i=0; i<n; i++) {
    let p = i
    for (let j=i+1; j<n; j++) {
      if (abs2(rows[j][i]) > abs2(rows[p][i])) p = j
    }
    const pivot = rows[p][i]
    if (!(abs2(pivot)>1e-26)) throw new RangeError('Singular slice block, change discretization')
    const inv = scale([pivot[0],-pivot[1]], 1/abs2(pivot))
    const temp = rows[p]
    rows[p] = rows[i]
    rows[i] = temp
    for (let k=i+1; k<=2*n; k++) rows[i][k] = mul(inv, rows[i][k])
    for (let j=0; j<n; j++) {
      if (i === j) continue
      const factor = rows[j][i]
      for (let k=i+1; k<=2*n; k++) {
        rows[j][k] = sub(rows[j][k], mul(factor,rows[i][k]))
      }
    }
  }
  return rows.map(row => row.slice(n))
}

module.exports = reduce
