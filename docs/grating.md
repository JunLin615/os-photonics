# Periodic TE diffraction

From the checkout root use Node 18+ and run `node tests/grating.cjs`.
This synthetic example has no external data or dependencies.

```js
const grating = require('./os_photonics/grating.cjs')
const input = {
  wavelength_nm:532, period_nm:800, thickness_nm:180,
  fill:0.5, ridge_n:1.8, groove_n:1,
  incident_n:1, substrate_n:1.5, angle_deg:0,
  harmonics:4, slices:80, fields:true
}
const {R, T, A, orders, balance_error, Ey} = grating(input)
console.table(orders)
console.log({R,T,A,balance_error})
```

## Geometry and normalization

An infinite nonmagnetic rectangular grating is invariant along y and
periodic along x with period P. The ridge occupies |x| < fill P/2 in
the centered cell for 0 < z < thickness. Elsewhere in the layer the
index is groove_n. Both indices can be positive reals or [n,k] for
n + i k, k ≥ 0. Supply indices evaluated at the vacuum wavelength.
The front and back are semi-infinite lossless positive-index media
(defaults 1). All lengths are nm. The incident unit Ey plane wave
travels in +z with angle_deg from the normal toward +x (default 0).
Time dependence is exp(−iωt). Only TE illumination in the xz plane
is supported. There is no polarization conversion in this geometry.

The signed orders m = −M … M appear in ascending order. Each has
kx_over_k0 = incident_n sin(angle) + m wavelength_nm/period_nm.
q_front and q_back are outgoing normal propagation constants divided
by k0 = 2π/wavelength_nm, with nonnegative real and imaginary parts.
The reflected field uses exp(−i k0 q_front z), the transmitted field
exp(i k0 q_back (z − thickness)). Their Ey amplitudes r,t refer to
the front and back faces respectively. Complex numbers are [real,imag].
Order powers R,T multiply squared amplitudes by Re(q) divided by the
incident normal propagation constant in the same units. Evanescent
orders carry zero normal power. Top-level R,T sum the orders.

With fields:true (default false), Ey[j][m+M] is the complex Fourier
coefficient at z = j dz_nm including the two faces. Sum these coefficients
times exp(i k0 kx_over_k0 x) to reconstruct Ey. The array absorption
gives dimensionless fractions of incident power per period and unit
y length, integrated over x and weighted by the z trapezoid rule
(half weight at each face). Its sum A is computed from Im(εr)|Ey|²
independently of the outgoing powers. balance_error = 1 − R − T − A.
Keep the inputs with the results to reproduce the calculation.

## Method and checks

Project the TE Helmholtz equation onto the retained harmonics. In units
of 1/k0 this gives E″ + Q E = 0, with Q the analytic Fourier convolution
of relative permittivity minus the diagonal squared transverse wave
numbers. Linear elements with lumped mass in z give a three-point
stencil and half weights at the faces. Exterior plane waves supply
outgoing derivative conditions including the incident source. A block
tridiagonal sweep solves for all nodes. No transfer of growing waves
across a thick slab is required.

The tests compare complex amplitudes against a quarter-wave film
and first-order weak-contrast diffraction, then check symmetry,
evanescence and loss balance. For the example above, changing one
discretization at a time gave the following calculated total reflectance.

| M (harmonics) | slices | R |
| ---: | ---: | ---: |
| 4 | 80 | 0.05957341 |
| 8 | 80 | 0.06027977 |
| 12 | 80 | 0.06034108 |
| 8 | 40 | 0.06024535 |
| 8 | 160 | 0.06028832 |

At M=8, doubling slices changes R by about 0.00000855 while adding
four harmonics changes it by about 0.0000613. These differences are
diagnostics for this sample only. Energy balance alone cannot establish
accuracy. Retain every propagating order on both sides and extra
evanescent orders. Refine both axes for the actual observable, especially
near cutoffs, sharp edges and resonances. A coarse z mesh can produce
spurious reflection even in a uniform medium. M=0 suppresses diffraction.
Defaults are M=4, slices=80. This small-grid solver accepts M=0…16 and
1…1024 slices, with work proportional to slices × (2M+1)³ and storage
proportional to slices × (2M+1)². Near-singular block pivots may fail.
Cases that do not converge within these limits need a larger solver.
