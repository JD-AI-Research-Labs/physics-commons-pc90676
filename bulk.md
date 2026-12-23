# A radial kinetic correction on Voronoi rays

In the Hartree normalization of [PC-90676](https://github.com/OpenRSI-Foundation/physics-commons/issues/5287), for $n$ electrons with spin degeneracy two and $p$ protons, we show
$$
                     H_{n,p}\ge -0.752(n+p).                       \tag{B1}
$$
This uses only analytic estimates from the literature, with explicit trials and exact arithmetic below. A stronger row gives $-0.659(n+p)$ using Theorem 2 of the [Read and Schulz preprint, v2](https://arxiv.org/pdf/2609.10478v2) and the analytic indirect-energy trial below. We also obtain $-0.731(n+p)$ using the numerical constants quoted by the proposal, subject to those inputs as explained in §1. Our strongest bound, $-0.598(n+p)$, uses two preprints, Read and Schulz and Pálsson, as detailed in the fourth row. The proof applies to clamped nuclei. Integration in the proton positions and positivity of their kinetic energy give the stated operator bounds. Together with the small-system estimates in this contribution, the four rows in table order give $B=329/375$, $B=5117/6000$, $B=4613/6000$ and $B=2093/3000$ in $H_{n,p}\ge-B(n+p-1)$ for nonempty systems. Indeed $(n+p)/(n+p-1)\le7/6$ for $n+p\ge7$. For $n+p=6$ the [six-particle bound](six.md) gives $B=279/400<2093/3000$. For $3\le n+p\le5$ use [the strict estimates](proof.md). The hydrogen atom has binding at most $1/2$ (equality for a clamped proton) and the remaining systems of one or two particles have nonnegative energy. These estimates improve the uniform coefficient $1.19$ and the coefficient $1.055$ without subtracting one in [Qian, #5642](https://github.com/OpenRSI-Foundation/physics-commons/issues/5642). They remain above the target hydrogen threshold.

We use [Qian's screened-potential comparison](https://github.com/QingyunQian/OpenProblemHunter/blob/f27745b9685411ca155b8b6db626ff94cd62a3b2/problems/PC-090676-result/proof.md) with a different screening profile. A portion of the kinetic energy now removes most of the singular attraction on each ray starting at a nucleus. The correction field ends before the ray leaves its Voronoi cell. Its length can be chosen independently on every ray, since only its radial derivative enters the divergence. The extra cost of a short cutoff is offset by the exact missing tail of the electrostatic field energy.

## 1. Kinetic and indirect energy inputs

Write $\rho$ for the electron density of a normalized state, $D(\rho)$ for Coulomb self-energy with the factor $1/2$, and $T$ for electronic kinetic energy. We use
$$
 \langle T\rangle\ge K_0\int\rho^{5/3},\qquad
 \left\langle\sum_{i<j}|x_i-x_j|^{-1}\right\rangle
             \ge D(\rho)-C\int\rho^{4/3}.                          \tag{B2}
$$
We give analytic choices yielding $K_0=2.231$, $C=1.633$. The standard indirect-energy inequality applies to the joint probability of positions after summing over spins.

**Kinetic estimate.** For the Lieb–Thirring eigenvalue ratio $L_{1,3}/L^{\rm cl}_{1,3}\le R$, duality gives $K_0=(3/10)(3\pi^2/R)^{2/3}$ or smaller. This includes the factor $1/2$ in $T$ and the two spin states. Equivalently, apply the scalar kinetic inequality to the spatial one-body matrix after summing over spin and dividing by two, using the Pauli bound. In [Frank, Hundertmark, Jex and Nam](https://arxiv.org/abs/1808.09017), (7), (27)–(28), Propositions 8 and 12 and (43) at dimension one give
$$
              R^2=\frac{3^5}{16}C_1^2
$$
as a sufficient squared ratio, where one may upper bound $C_1$ by any trial in (35).

Here is a trial with elementary integrals. Take $\gamma=17/16$, $\tau=(2\gamma-1)/(2\gamma)$ and
$$
 f(t)=\min(1,(\tau/t)^\gamma),\qquad
 \varphi(s)=10(1-s^{1/3})^2\mathbf1_{[0,1]}(s).
$$
Then $\int_0^\infty f^2=\int_0^\infty\varphi=1$. Write $\varphi(s)=\sum_p c_p s^{p-1}$ on its support, with $p=1,4/3,5/3$ and coefficients $10,-20,10$. Let $g(t)=\int\varphi(s)f(st)\,ds$. For $t\le\tau$ we have $g(t)=1$. For larger $t$, splitting at $u=\tau/t$ gives
$$
 1-g(t)=1-u^\gamma\sum_p\frac{c_p}{p-\gamma}
      +\sum_p\frac{c_p\gamma}{p(p-\gamma)}u^p =\sum_j h_j u^j.
$$
Thus the square of the trial value for $C_1$ is
$$
 \left(\int\varphi^2\right)
 \left(\int_0^\infty\frac{(1-g(t))^2}{2t^{3/2}}\,dt\right)^2
 =\left(\sum_{p,q}\frac{c_pc_q}{p+q-1}\right)
   \frac{1}{4\tau}\left(\sum_{j,k}\frac{h_jh_k}{j+k+1/2}\right)^2 .
$$
This yields the claimed kinetic coefficient.

**Indirect energy estimate.** Use [Lewin, Lieb and Seiringer](https://arxiv.org/abs/2203.12473), Theorem 1, (24)–(26) and the formula for $\Psi_{\sigma,\delta_0}$ in Remark 3. Choose a radial probability $\sigma$ with cumulative mass
$$
 M(r)=
 \begin{cases}
  a r^3,& r\le1,\\
  1-(1-a)r^{-3},& r>1,
 \end{cases}
 \qquad a=1/10.
$$
Its energy is
$$
 D(\sigma)=\tfrac12\int_0^\infty M(r)^2 r^{-2}\,dr
 =\tfrac12\big[a^2/5+1-(1-a)/2+(1-a)^2/7\big].
$$
Set $V_\sigma=\sigma*|x|^{-1}$ and $\chi(r)=r^3(1-rV_\sigma(r))$. By Newton's theorem $1/r-V_\sigma(r)=\int_r^\infty (1-M(s))s^{-2}\,ds$. Hence $\chi(r)=r^3-3(1+a)r^4/4+ar^6/2$ for $r\le1$, and $(1-a)/4$ thereafter. This function is nondecreasing since the inner derivative is $3r^2(1-r)(1-ar(1+r))$. Consequently $r^3\chi(r)$ is admissible in (24), as
$$
 x^3\chi(y)+y^3\chi(x)\le x^3\chi(x)+y^3\chi(y).
$$
This checks admissibility directly even though the trial measure has unbounded support. Thus $I(\sigma,\delta_0)\le4\pi\int_0^\infty\chi(r)r^{-2}\,dr=4\pi(1/2-2a/5)$. Inserting these quantities into $\tfrac32(2I D(\sigma)^2)^{1/3}$ gives $C=1.633$ or better. The rational checks use $3.14159<\pi<355/113$.

**Second row only.** For comparison we include the constants used in the proposal and in #5642. These take as inputs $R\le1.456$ from Frank et al., Theorem 1, giving $K_0=2.235$, and $C=1.58$ from Lewin et al., (7). The latter in particular is reported from numerical optimization. We do not certify the numerical evaluations in those papers. The $0.731$ estimate is an implication of (B2) with these constants. The other three rows do not use these numerical inputs.

**Third row.** The [maintainer's comment on #5287](https://github.com/OpenRSI-Foundation/physics-commons/issues/5287#issuecomment-7987999666) points to [Read and Schulz, Theorem 2](https://arxiv.org/pdf/2609.10478v2#page=3), which gives $R\le 2/\sqrt3$ in every dimension. The same duality and spin factors give $K_0=2.608$ rounded down. The script checks this after cubing with $R^2=4/3$. This line uses the theorem of that preprint as an input and the above explicit $C=1.633$ trial. The maintainer's own floating-point benchmark of about $1.80|E_a|$ per particle is useful context. Our $0.659$ is below $1.32|E_a|$ per particle. We use no numerical value from the benchmark.

**Fourth row.** Use the same kinetic coefficient as in row three. Apply [Pálsson, Theorem 1, Eq. (2) with the improvement parameter set to zero](https://arxiv.org/pdf/2612.12980v1#page=2) to the electron state at fixed nuclei. In the notation of (B2) the indirect-energy coefficient can then be taken as
$$
          C=\tfrac9{10}(4\pi/3)^{1/3}<1.451 .
$$
We round up to $1.451$ and verify the rounding by cubing. This estimate takes both recent preprint theorems as inputs. We do not rely on the strict improvement in Pálsson's Theorem 2 or on numerical evaluations of the optimal constants.

## 2. Screening with a retained boundary term

Only distinct fixed nuclear positions and $n,p>0$ need consideration. In a Voronoi cell write $r$ for distance to its nucleus. For parameters $0<m<1$, $h>0$, set
$$
 v(r)=1/r-w(r),\qquad
 w(r)=
 \begin{cases}
 m(2-r/h^2)/h^2 & r\le h^2,\\
 m/r & r\ge h^2 .
 \end{cases}
$$
Thus $v$ is positive decreasing. Let $S(\omega)$ denote the distance along a unit direction $\omega$ to the cell boundary, possibly infinite. Write $\langle\cdot\rangle_\omega$ for uniform angular average about each nucleus. Then
$$
 D(\rho)-\int \rho(x)\sum_j |x-y_j|^{-1}\,dx
       +\sum_{j<k}|y_j-y_k|^{-1}
 \ \ge\ -\int\rho(x)v(r)\,dx
         -\sum_{\rm cells}\left(\frac{2m^2}{3h^2}
                   -\left\langle \Gamma(\sqrt S)\right\rangle_\omega\right),
                                                                    \tag{B3}
$$
where
$$
 \Gamma(q)=\int_q^\infty\frac{(1-m\min(1,(u/h)^4))^2}{u^3}\,du,
 \qquad\Gamma(\infty)=0.
$$

To see this, smear each nucleus on a uniform spherical shell of radius $\epsilon$ less than half the minimum separation and less than $h^2$, and denote their total charge by $\nu$. Test
$$
 D(\nu-\rho)\ge\int\Phi\,d(\nu-\rho)
                 -\frac1{8\pi}\int |\nabla\Phi|^2
$$
with $\Phi(x)=1/\max(r,\epsilon)-w(r)$. This is a continuous piecewise radial potential with matching values at cell faces and square-integrable gradient. The inequality follows by completing the square of Coulomb fields. Each full-space radial copy contributes $1/(2\epsilon)-w(\epsilon)+2m^2/(3h^2)$ to the Dirichlet integral including $1/(8\pi)$, by the shell potential identity and $\frac12\int_0^\infty r^2 |w'|^2 dr=2m^2/(3h^2)$. In the cell the integral stops at $S$ on each ray. The missing tail $\tfrac12\int_S^\infty r^2 |v'|^2\,dr$ is exactly $\Gamma(\sqrt S)$ by $r=u^2$. The shell value of $\Phi$ is $1/\epsilon-w(\epsilon)$, and the shell self-energy to subtract is $1/(2\epsilon)$ per nucleus. Mutual shell repulsions are unchanged. Sending $\epsilon$ to zero gives (B3) by Coulomb integrability.

## 3. A separate kinetic comparison on each ray

For each ray choose a cutoff $b\ge0$ with $b^2\le S$. For $b>0$ use
$$
 F_b(r)=P\,\frac{(1-r/b^2)_+}{1+cr},\qquad
 W_b(r)=\tfrac12(F_b'(r)+2F_b(r)/r-F_b(r)^2).
$$
Take $F_0=W_0=0$. We will use finitely many $b$ with a measurable choice depending on $S$. For a compactly supported smooth wave function use just the radial part of its kinetic energy in each cell. Completing the square with $\partial_r+F_b$ in the measure $r^2 dr$ shows
$$
                     \langle T\rangle\ge\int\rho(x)W_b(r)\,dx.     \tag{B4}
$$
There is no boundary term because the coefficient vanishes at the outer endpoint and is bounded near zero. No angular derivative acts on the choice of $b$. Integrate over directions and the remaining coordinates and sum over electrons. The bound extends by density and the Coulomb form bound.

Use a fraction $\delta$ of (B4) and $1-\delta$ of the first estimate in (B2), writing $K=(1-\delta)K_0$. Add (B3) and the indirect estimate. After adding $\mu n$ to the energy, minimize pointwise in $\rho\ge0$. With $r=u^2$ and $z=u\rho^{1/3}$ the integrated cost on a ray, in the angular-average convention, is
$$
 8\pi\int_0^{\sqrt S} L(A_b(u),Cu)\,du,\qquad
 L(A,B)=\sup_{z\ge0}(Az^3+Bz^4-Kz^5),\qquad
 A_b(u)=r(v(r)-\mu-\delta W_b(r)).
$$
Indeed $4\pi r^2 dr=8\pi u^5 du$. In particular if a choice of $b\le\sqrt S$ gives
$$
 \frac{2m^2}{3h^2}+8\pi\int_0^{\sqrt S} L(A_b(u),Cu)\,du
                 -\Gamma(\sqrt S)\le\mu                            \tag{B5}
$$
on every ray, we obtain $H_{n,p}\ge-\mu(n+p)$.

## 4. A rational certificate on all ray lengths

The rows below are checked by [check_bulk.py](check_bulk.py), with output [results_bulk.txt](results_bulk.txt).

| $\mu$ | $K_0$ | $C$ | $\delta$ | $m$ | $h$ | $P$ | $c$ |
|---|---|---|---|---|---|---|---|
| 0.752 | 2.231 | 1.633 | 0.141 | 0.617 | 0.781 | 6.507 | 2.339 |
| 0.731 | 2.235 | 1.58 | 0.144 | 0.611 | 0.785 | 6.374 | 2.263 |
| 0.659 | 2.608 | 1.633 | 0.146 | 0.615 | 0.835 | 6.232 | 2.35 |
| 0.598 | 2.608 | 1.451 | 0.158 | 0.593 | 0.846 | 5.778 | 2.07 |

Use cutoffs $b=0$ and $j/256$ for $96\le j\le384$. Partition $\sqrt S$ at the nonzero cutoffs. On each interval, including the unbounded last one, use the best certified cost among all cutoffs up to its left endpoint. Bound the nonnegative integral in (B5) by integrating to the right endpoint and subtract the decreasing $\Gamma$ evaluated there. For $q\ge h$ this is $(1-m)^2/(2q^2)$. For $q<h$ add to $\Gamma(h)$ the quantity
$$
 \frac1{2q^2}-\frac1{2h^2}-\frac{m(h^2-q^2)}{h^4}
                      +\frac{m^2(h^6-q^6)}{6h^8}.
$$

The integrand is zero for $u\ge2$ by $v(r)\le1/r$, $b<2$ and $\mu-1/4>C^2/(4K)$. Partition $[0,2]$ in $u$ with step $e=1/512$, including every cutoff. On each cell $A_b$ has continuous first derivative after taking one-sided values at the endpoints. Its second derivative in $u$ on each smooth piece is bounded below by $-D$ with
$$
 D=\frac{4m}{h^2}+2\mu+
 \delta P\left((8/3)^2+c\right)
           \left(\frac83+\frac{5P}{2c}\right).                    \tag{B6}
$$
Use the appropriate one-sided values at the cutoff. Indeed $r(v(r)-\mu)=1-mx(2-x)-\mu r$ with $x=\min(1,r/h^2)$ gives the first two terms by differentiation, with a continuous first derivative at $u=h$. For $0<u<b$ let $F=F_b$, $H=F^2-F'$ and $Q=P(b^{-2}+c)$, primes denoting $r$ derivatives. Then $F'=-Q/(1+cr)^2$, $H,H''\ge0$, and
$$
 \frac{d^2}{du^2}(-r W_b(r))
  =-2F'-4rF''+H+5rH'+2r^2 H''
  \ge -9rF''+10rFF'.
$$
Here $rF''\le8Q/27$, $r|F'|\le Q/(4c)$ and $0\le F\le P$. As $b\ge3/8$ for positive cutoffs, this proves (B6).

Adding $D u^2/2$ makes $A_b$ convex on each cell. Thus $A_b$ lies below its linear interpolant plus $De^2/8$. The function $L$ is increasing in both arguments and jointly convex, being a supremum of linear functions with nonnegative slopes. Consequently the integral on each cell is at most the trapezoidal sum of endpoint pressures evaluated with $De^2/8$ added to the first argument. The second argument $Cu$ already interpolates linearly.

The code uses the $10^{-9}$ grid, rounding the shifted first argument without the kinetic term upwards, then rounding the kinetic term $-\delta rW_b(r)$ and the second argument upwards separately. If $4KA+B^2\le0$, then $L=0$. Otherwise
$$
 z_*=\frac{4B+\sqrt{16B^2+60KA}}{10K},\qquad
 L=z_*^4(2Kz_*-B)/3 .
$$
Here $z_*>B/(2K)$, so the final expression is increasing for larger $z$. With scaled $A,B,K$, round the radical up using integer square root plus one and then the resulting cost up to the same grid.

For efficiency start with trapezoids for $b=0$. Each positive cutoff replaces those on $[0,b]$ by trapezoids with the kinetic term, including its value from the left at $b$. The script stores the difference of these two rounded sums so the original terms cancel exactly. This adjustment is independent of the upper integration limit once the latter is at least $b$. The code takes the minimum adjustment among admissible choices and uses $355/113$ for the final upper bound on $\pi$. Its successful comparisons prove (B5) on the full half-line.
