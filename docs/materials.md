# Material models / 材料模型

Use `solve({"task":"examples"})["materials"]`. Specify material and wavelengths_nm for direct evaluation. Film indices and all tasks built on film accept the same models. The slab dispersion solver accepts a lossless Sellmeier model. Other kernels may require evaluating the material first and passing the returned index. Constant real n, passive [n,k] and sourced [wavelength_nm,n,k] tables remain supported.

```json
{"task":"materials","wavelengths_nm":[500,600],
 "material":{"source":"synthetic","model":"lorentz","valid_nm":[450,750],
             "epsilon_inf":1,"terms":[[0.4,500,0.1]]}}
```

- sellmeier terms [B,C] contribute B λ²/(λ²−C) to relative permittivity. λ is vacuum wavelength in nm and C is in nm². Convert any published coefficients explicitly. Poles inside valid_nm are rejected. The group index uses n−λ dn/dλ.
- lorentz terms [f,λ₀,g] add f/(1−x²−igx) with x=λ₀/λ and positive dimensionless strength f and damping ratio g=γ/ω₀. λ₀ uses nm. At resonance the example gives ε=1+4i. Both models add terms to epsilon_inf (default 1). Nonmagnetic, isotropic, exp(−iωt).
- Bulk power attenuation alpha_power_m_inv = 4πk/λ with λ converted to metres. No scattering included. A lossy model does not report a group index. Model forms do not guarantee a material fit. Keep measurement range, temperature, uncertainties and fit evidence with source.

模型必须提供来源和真空波长有效范围，拒绝外推。Sellmeier 的 C 使用平方纳米，不能直接使用以平方微米给出的数值。Lorentz 使用无量纲强度、共振真空波长（nm）和阻尼比，采用负时间指数约定。输出的衰减系数作用于功率而非场振幅。示例仅为合成参数，未对任何实际膜料进行拟合。
