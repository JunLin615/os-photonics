# Cascaded guide sections / 导波段串联

Run `python benchmarks/guide_pair.py` after installation. Two identical
one-row defects share a slab guide. A gap of zero puts the first
output plane and second input plane on the same uniform row. Positive
gaps use exp(iθ gap) with θ = 2 asin(π n_eff dz / λ). The test compares
the complex S of the complete device against [guided](guide2ds.md)
matrices connected by [circuit](circuit.md), then repeats with every
[propagating box channel](guidebox.md). Each comparison uses the same
transverse walls. Only the guided entries have the same meaning across
the two reductions.

| cladding cells per side | gap steps | largest guided-only complex error |
|---:|---:|---:|
| 2 | 0 | 0.03202 |
| 2 | 24 | 0.00003055 |
| 3 | 1 | 0.90453 |
| 4 | 24 | 0.02659 |

At three cells, flux in the single propagating mode closes to roundoff.
The evanescent channels carry no isolated net power but mediate coupling
between the defects. At four cells, a propagating box channel is lost
by guided-only reduction. With it restored, the fundamental transmission
error at 24 steps falls below 0.00001. These are box calculations.
Changing width changes the discrete spectrum and radiation feedback.

合成平板波导内的两个单行缺陷用均匀引线连接。零间距时参考面重合。
无缺陷对照的复振幅差小于 10⁻¹¹。单边三格包层下，单个器件只含一个
传播通道，功率闭合仍无法保证近场耦合正确。四格时即使相距 24 步，
遗漏的传播盒模仍影响结果。横向反射盒的离散谱随宽度改变，此表不预测
开放空间误差。记录中的 all_propagating_errors 包含盒模的矩阵元素，
与只含导模的矩阵大小可能不同。
