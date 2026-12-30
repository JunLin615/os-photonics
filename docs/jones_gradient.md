# Transfer across polar gradients / 极向梯度迁移

Start with [the polar-gradient shell](winding_green.md). At each
fixed grid, orientation, wavelength, radius and window, tabulate the
difference between the direct voxel and spherical collocation
endpoints for three slopes g of the index factor 1 + g z/R.

```sh
python benchmarks/jones_odd_voxel.py >odd_voxel.jsonl
python benchmarks/jones_gradient.py >training.jsonl
cat training.jsonl odd_voxel.jsonl | python benchmarks/jones_gradient.py --compare >transfer.jsonl
```

## Opposite slopes / 相反梯度

The gradient −0.75 is the z-reflection of +0.75. This swaps
the two incident waves. Rotating their transverse polarizations
together by a quarter turn and removing a common phase maps the
relative phase φ to π−φ. For these axial quadratic responses, the
threefold symmetry suffices to permit any common rotation. In the
circular basis the two spins have distinct characters under 120°,
so their cross terms vanish. Only Fz changes sign on z-reflection.

Generate `held.jsonl` with `python benchmarks/jones_gradient.py --held`
and run
`cat odd_voxel.jsonl held.jsonl | python benchmarks/jones_gradient_mirror.py`.
Comparing reflected extrema against the original windows, collocation
meets the refinement tolerances on 72/72 windows for each observable.
Voxel counts in Fz, Tz, net and other order are 0, 3, 0 and 23.
Averaging the two endpoint estimates gives 37 axial passes and
0/72 joint passes. These are averages of bounds, not extrema of
an averaged response.

反射 z 交换两束，再把偏振共同旋转四分之一圈，去掉整体相位，
得到 π−φ。三重旋转下两圆偏振的特征值不同，轴向二次量无交叉
项。镜像只令轴力反号。迭代球壳四量各 72 窗均满足精度变化门槛，
体素分别 0、3、0、23 窗。平均端点只让轴力通过 37 窗，联合仍为零。

## Endpoint corrections / 端点修正

For [the retrospective comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235652607),
subtract a prediction of each endpoint error at g = 0.75.
The constant predictor uses g = 0. The linear predictor uses 0
and 0.5 with weights −0.5 and 1.5. The quadratic predictor uses
−0.5, 0 and 0.5 with weights 0.375, −1.25 and 1.875. Propagate
the target refinement change plus the sum of the absolute weighted
training changes. A reversed endpoint pair is unresolved.

| Method | Joint passes / 72 | Windows with reversed endpoints |
| --- | ---: | ---: |
| Constant | 7 | 46 |
| Linear | 64 | 8 |
| Quadratic | 26 | 34 |

The linear method leaves eight force intervals reversed. The
quadratic method can fare worse because an extremizing phase may
change with g. There is no error guarantee between training points.
These are synthetic diagnostics on already seen targets.

相同网格、方向、几何和相位窗下，用三个极向梯度的端点残差
预测已查看的 g = 0.75。常值、线性、二次分别联合通过 7、64、
26 窗。精度判据沿用原双端限制与参考变化门槛，训练变化按系数
绝对值传播。线性剩余 8 窗轴力端点倒置，保留未决。极值相位
可能切换，提高次数不保证改善。未获连续域误差界。
