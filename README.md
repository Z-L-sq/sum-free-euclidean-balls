# Sum-free subsets of Euclidean balls

**欧氏球内的无和集** · [English proof draft](pdf/Sum-free-balls.pdf) · [圆盘证明](pdf/Sum-free-balls.pdf#page=9)

如果集合中任意两点的向量和都不在集合中，它最多能占实心球多大比例？这份草稿提出，对所有维数至少为 2 的原点中心球及其可逆线性像，占比至多为 **249/500**。有限算术已复算，几何和分析推导仍需独立审阅。

> **Status — proof draft for review.** The proposed estimate concerns origin-centered solid balls and ellipsoids. The general conjecture for origin-symmetric convex bodies is outside this result.

A measurable set $S$ is sum-free when no $x,y,z\in S$ satisfy $x+y=z$, allowing repeated points. For a solid ball $B$ centered at zero in dimension $d\ge2$, the proposed bound is

$$
S\subseteq B\quad\Longrightarrow\quad |S|\le\frac{249}{500}|B|\qquad(S\text{ sum-free}).
$$

An invertible linear map preserves the additive condition and the volume ratio. The starting point is Conjecture 1.2 and the symmetrization in Lemma 3.2 of [Ghosal and Tsarev](https://arxiv.org/abs/2607.07991).

| Route | What to review | What the programs check |
| --- | --- | --- |
| [Disk, pp. 1 and 9–10](pdf/Sum-free-balls.pdf#page=9) | Average rotated and scaled triangular lattices over the disk. | [check_disk.py](checks/check_disk.py) enumerates 346,531 admissible subsets of 27 antipodal pairs and verifies eight weighted bounds, yielding 238429/479115 in the disk argument. |
| [Dimensions ≥ 3, pp. 1–8](pdf/Sum-free-balls.pdf) | Lift the volume problem to a sphere, then use angular comparisons and spherical harmonics. | [check_sphere.py](checks/check_sphere.py) verifies vector identities, discrete assignments, rational comparisons through even degree 510 and arithmetic for the tail estimate. |

The scripts check finite steps. Independent review should also address the geometric reductions, integrations and analytic estimates. There is no Lean formalization in this repository.

## Reproduce the finite checks

Use Python 3.10+ with assertions enabled. The Python programs use only the standard library. From the repository root, run the following in a POSIX shell.

```sh
cd checks
python check_disk.py
python check_sphere.py
```

[Recorded output](CHECKS.md) · [Automated checks](.github/workflows/checks.yml)

## Typesetting

Compile the [XeLaTeX source](source) twice from that directory using the matching PDF basename. The layout uses Palatino Linotype, Segoe UI and Consolas.

## Related work by ZLsq

- [Centered maximal halos of finite unions of intervals](https://github.com/Z-L-sq/centered-maximal-interval-halos)
- [Rotation overlap of half-measure sets on the circle](https://github.com/Z-L-sq/circle-rotation-overlap)
- [Symmetric subsets and the folding problem](https://github.com/Z-L-sq/symmetric-subsets-folding-lean)
