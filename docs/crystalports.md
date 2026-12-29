# Biased crystal ports / 晶体双向端口

```json
{"task":"crystalports","source":"synthetic bias","wavelength_nm":600,"substrate_n":1,"mirror_gap_nm":150,"layers":[{"bias_axis":[0,0,1],"n_plus":1.6,"n_minus":1.5,"n_parallel":1.55,"thickness_nm":425}]}
```

Use `python -m os_photonics < request.json`. Supply a source label and
[oblique](oblique.md) layers between two real positive propagating ports.
For exp(−iωt), fix kx/k0 = incident_n sin(angle_deg) on both sides.
component can be passed to [circuit](circuit.md) after making its labels
unique and matching media, axes, kx and planes. Input and output are
power waves in √(W/m) per unit invariant width. Order is front x,y then
rear x,y, in fixed tangential electric axes. Reference planes are at the
outer interfaces in nm. Divide electric amplitudes by the inverse square
root of each normal admittance (n/cosθ for x, n cosθ for y).

For rear incidence rotate laboratory coordinates by π about x, reverse
layer order and rotate all material axes including axial bias with this
proper rotation. Negate the local y amplitudes when changing bases.
onsager_error tests the largest absolute entry of
S(kx,b) − transpose(S(−kx,−b)), reversing every bias but keeping loss.
fixed_k_asymmetry instead compares S with its own transpose. Even a tilted
reciprocal dielectric can be asymmetric at fixed nonzero kx. The
return_port circuit's reciprocal flag also tests only fixed-k symmetry.

Optional mirror_gap_nm places a perfect electrical conductor in the
substrate half space. Each channel traverses the gap with phase
2π gap_nm sqrt(substrate_n²−(kx/k0)²)/wavelength_nm. Reflection negates
both tangential fields. The circuit eliminates all repeated returns and
reports conditioning. Its example excitation is unit front x, with
return_port.S mapping arbitrary front inputs. No lateral walkoff,
aperture clipping or finite beam overlap is included.

例中无损圆偏振层后接四分之一波长空气隙，镜面使间隙入口导纳为零。
每个本征态的独立反射系数为 (cos δ+i n sin δ)/(cos δ−i n sin δ)，
δ=2πnd/λ。[测试](../tests/crystalports.cjs) 核对两个复系数、无损功率、
有损各向同性双端口和倾斜偏置的反转关系。合成例 x 入射时，
交叉偏振返回功率约 23.18%。该功率包括腔内反复反射。
