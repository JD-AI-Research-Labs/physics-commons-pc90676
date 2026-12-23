# PC-90676 · Hydrogen stability through five particles and a general stability estimate

**Proposed proof of milestone 1** of [Physics Commons PC-90676](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90676), pending expert review. In the atomic units of the question, with $n$ electrons and $p$ protons, the result is
$$
 E_{n,p}\ge -0.4975(n+p-1)>(n+p-1)E_a,\qquad
 E_a=-\frac{1836.15}{2\cdot1837.15},\qquad 3\le n+p\le5.
$$
It holds for arbitrary clamped proton positions and thus also for moving protons. The conjectured bulk threshold and the full hypothesis [Brydges and Martin, Eq. (7.33)](https://arxiv.org/pdf/cond-mat/9904122#page=105) remain open.

[Qingyun Qian, #5642](https://github.com/OpenRSI-Foundation/physics-commons/issues/5642) covered every sector with one electron or one proton in this range. Three sectors requiring at least two particles of each species remained for this milestone.

| System | $(n,p)$ | Lower bound in Hartree | Method |
|---|---|---:|---|
| $\mathrm H_2$ | $(2,2)$ | $-1.49$ | Two-centre orbital and pair projection |
| $\mathrm H_2^-$ | $(3,2)$ | $-1.99$ | Same estimates with spin occupancy |
| $\mathrm H_3^+$ | $(2,3)$ | $-1.98$ | Repulsion split around a closest proton pair and a three-distance vector field |

[The two-proton proof](proof.md) takes up the projection suggested in [Yue Ma's proposal #5287](https://github.com/OpenRSI-Foundation/physics-commons/issues/5287). Separation in prolate coordinates gives certified bounds on both parities. A radial comparison controls a moment of the exact ground orbital without approximating its wave function numerically. Section 5 also gives the remaining cases, including a separate two-variable check using Qian's field.

[The three-proton proof](three.md) assigns part of the electron repulsion to each electron and uses a vector field with polynomial coefficients in three compactified radii. Affine bounds eliminate the angles. The certificate covers all shapes and sizes of the proton triangle, including collinear configurations.

[The six-particle extension](six.md) gives the weaker estimate $E_{n,p}\ge-279/80$ when $n+p=6$. It uses both the even and the odd orbital in a pair projection and another application of the same three-distance field. This extra finite step allows the factor $7/6$ in passing from the estimates proportional to $n+p$ to a bound proportional to $n+p-1$ for larger systems.

## General stability estimate

Our [general estimate](bulk.md) retains the electrostatic field energy saved outside each Voronoi ray and completes a kinetic square separately along that ray. For every $n+p\ge 1$ we obtain the following bounds in Hartree. The rows differ in the kinetic and indirect-energy theorems used.

| Inputs | $H_{n,p}\ge-\mu(n+p)$ | $H_{n,p}\ge-B(n+p-1)$ |
|---|---:|---:|
| Explicit analytic trials for [Frank et al.](https://arxiv.org/abs/1808.09017) and [Lewin et al.](https://arxiv.org/abs/2203.12473) | $\mu=0.752$ | $B=329/375$ |
| Taking their numerical constants as given | $0.731$ | $5117/6000$ |
| [Read and Schulz, Theorem 2, v2](https://arxiv.org/pdf/2609.10478v2) and our explicit indirect-energy trial | $0.659$ | $4613/6000$ |
| Read and Schulz with [Pálsson, Theorem 1, v1](https://arxiv.org/pdf/2612.12980v1) | $0.598$ | $2093/3000$ |

The first line already improves Qian's coefficients $1.055$ and $1.19$. The [maintainer's note](https://github.com/OpenRSI-Foundation/physics-commons/issues/5287#issuecomment-7987999666) suggested the newer kinetic input. The strongest line relies on both recent preprints. It remains above the target for milestone 2.

## Reproduction

Use Python 3.9 or later with the standard library, and Clang or GCC with C++17 and signed 128-bit integer support. Run from this directory in a shell with pipeline error checking.

~~~sh
set -e
set -o pipefail
work=$(mktemp -d)
python3 -I -B check.py | diff -u results.txt -
python3 -I -B check_bulk.py | diff -u results_bulk.txt -
c++ -O3 -std=c++17 three.cpp -o "$work/three"
python3 -I -B coefficients.py | "$work/three" | diff -u results_three.txt -
~~~

The comparisons print nothing on a match. [check_bulk.py](check_bulk.py) verifies all four rows in the general estimate and the analytic input bounds as recorded in [results_bulk.txt](results_bulk.txt). [check.py](check.py) certifies 795 intervals and 399 squares as recorded in [results.txt](results.txt). [coefficients.py](coefficients.py) reads [field.txt](field.txt), constructs the exact polynomial controls and verifies derivative bounds. [three.cpp](three.cpp) receives the scaled controls, checks the entire domain and reports the accepted cubes by depth. The [reference run](results_three.txt) certified 715155 cubes. Floating-point suggestions of candidate tangents can affect subdivision counts on different systems. Every accepted cube is verified with integer inequalities. The proof uses the successful checks together with the analytical reductions.

For the additional [six-particle checks](six.py), compile [three.cpp](three.cpp) again with the modified weights. In the same shell and working directory use

~~~sh
c++ -O3 -std=c++17 -DSIX three.cpp -o "$work/six"
{ python3 -I -B six.py; python3 -I -B coefficients.py | "$work/six"; } | diff -u results_six.txt -
~~~

The [reference output](results_six.txt) records 67 and 528 intervals in the two-centre checks and 111830 additional cubes in the three-centre check.

See the [work log](log.md) for the source comparison and review history and the [license](LICENSE.md) for reuse. Jacob Damböck directed and authorized the research workflow. OpenAI Codex (GPT-6) and collaborating Codex agents carried out the research, writing, software checks and internal audits.
