# Passive Mueller estimation / 物理约束穆勒反演

```python
from os_photonics import solve
q = solve({"task":"examples"})["physicalfit"]
for sigma in (.01, .006):
    q["observations"][0]["sigma_W"] = sigma
    r = solve(q)["result"]
    print(r["original"]["status"], r["status"], r["lower_chi2"], r["fit_chi2"])
```

Use [mueller](mueller.md) records, conventions, weights and splits.
Up to 4096 observations. original always preserves the unrestricted fit.
Rank deficiency returns without selecting an arbitrary physical solution.
Otherwise minimize fit χ² over real Mueller matrices with positive
semidefinite coherency H and maximum gain M₀₀ + ‖M₀,₁:₃‖ ≤ 1. These
conditions allow statistical Jones mixtures with passive mean power.
No additional reverse-side constraint or prescribed material is assumed.

In row-major coordinates let f be half the weighted χ² and L the maximum
absolute row sum of the whitened design Gram matrix. Apply primal-dual
splitting to f/L, projecting H onto the PSD cone by eigenvalue truncation
and projecting the dual variable u onto the Lorentz cone. The row selector
has norm one. Step sizes 0.9 and 0.5 satisfy 1/0.9 − 0.5 > 1/2. Scale
each candidate down if required by the power limit. Keep the best feasible
matrix and its fit and holdout residuals. Only fit data enter the gradient.

For any feasible X, u·X₀ ≤ u₀. For G with the same dimensions as X,
G·X = 4 tr(H(G) H(X)) and 0 ≤ tr H(X) ≤ 1. Thus a supporting plane at Y
with g = ∇f(Y)/L yields a global lower estimate

    f(Y) + L [min(0, 4 λmin(H(g + row0(u)))) − g·Y − u₀].

Here row0(u) inserts u into an otherwise zero matrix. Multiply by two to
report lower_chi2. bounded means the difference from fit_chi2 is within
chi2_gap (default 0.001), subject to floating-point error. budget leaves
that gap unresolved after max_steps (default 2000, limit 10000). Neither
a small optimization gap nor the original linear standard errors give
confidence intervals for constrained estimates. Check the fit cost and
independent validation. No automatic calibration changes are applied.

合成反例用四面体输入态与检偏器，拟合数据按 V 翻号产生，故意违反完全正性。
无约束解为 diag(1,1,1,−1)，拟合残差近零。等权约束解为
diag(1,1/3,1/3,−1/3)，χ² = 160000/27。四面体二阶矩为 I/3，
故三个偏振对角元对代价的权重均为强度对角元的 1/9。
完全正性要求 M₁₁+M₂₂−M₃₃ ≤ M₀₀，被动性要求 M₀₀ ≤ 1，
上式解达到这两个条件下的最低代价。留出点按约束解生成，
只用于检查数据隔离。这些互相矛盾的合成输入不能作为器件有效性的证据。
改变首个读数标准差后，简单截断不再给出加权最优解。
