# Passive dispersion fitting / 被动色散拟合

```python
from os_photonics import solve
case = solve(dict(task="examples"))["oscfit"]
fit = solve(case)["result"]
if fit["status"] == "accepted":
    layer = dict(n=fit["material"], material_id=fit["material_id"], thickness_nm=100)
    print(solve(dict(task="film", wavelength_nm=532, angle_deg=35, polarization="p",
                     layers=[layer], substrate_n=1.5))["result"]["A"])
```

Supply a named material, source, kind (synthetic or measured), known
epsilon_inf and one to eight candidate Lorentz lines. Each has positive
resonance_nm and gamma_over_omega0. Supply distinct vacuum wavelength_nm
rows with passive n+i k, strictly positive sigma_n, sigma_k and split of
fit or holdout. All observations should represent the same material,
temperature and batch. Validation stays within the fit wavelength range.
Archive raw inputs separately. The returned [material](materials.md)
is labeled fitted and retains the source kind.

At each fit point transform the complex permittivity residual to
δε/(2(n+i k)) using the observed index. Weight its real and imaginary
parts by inverse standard uncertainty. This gives a linearized objective,
assuming small independent errors. Enumerate subsets of the fixed line
library, solve weighted least squares with reorthogonalized QR, discard
negative strengths and minimize the fit objective. Small relative pivots
reject indistinguishable bases. The pivot indicator is order dependent.
Line centres, widths and background are fixed. If all amplitudes vanish
the output is a constant index table.

Check the actual complex square root on all samples. max_fit_z and
max_holdout_z separately bound the largest absolute standardized n or k
residual. Rejection withholds the model. Held data cannot move the fitted
coefficients. A passing check does not exclude additional spectral lines
or support extrapolation. Do not tune the basis on a validation set and
then claim an independent check on that same set.

合成算例以六位小数记录 n、k，拟合得到振子强度约 0.720000 和 0.040000。
对留出行单独改变 k，拟合系数不变，验证失败并停止输出可用材料。
线性化只用于求解，判定依据为重新计算的折射率残差。各行须明确标记
fit 或 holdout，不能将同一波长重复用在两组。仅支持给定的正阻尼
振子库和正背景介电常数。不能据此推断材料唯一性、校准漂移或波段外响应。
