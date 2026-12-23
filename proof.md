# The two-proton sectors with two and three electrons

We use Hartree units throughout. For the Hamiltonian of [PC-90676](https://github.com/OpenRSI-Foundation/physics-commons/issues/5287) we obtain the following estimates uniformly in the clamped proton positions.
$$
 E_{2,2}\ge -1.49,\qquad E_{3,2}\ge -1.99 .                         \tag{1}
$$
In particular both sectors satisfy $E_{n,2}>(n+1)E_a$ for $E_a=-1836.15/(2\cdot1837.15)$. No claim about the existence of bound states is needed.

We use the projection on two copies of the lowest spatial orbital suggested for the molecule in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5287). For three electrons one must count its occupancy with spin. We give bounds on the orbital and its complement by separating the two-centre problem. One radial comparison controls a moment of the *actual* ground orbital. All numerical steps in the proof are rational inequalities checked by [check.py](check.py).

## 1. Reduction to one-electron bounds

Place the protons symmetrically about the origin on the third axis, at distance $R>0$ from each other. Let $r_1,r_2$ be the distances of a point $x$ from them and write
$$
 h=-\tfrac12\Delta-r_1^{-1}-r_2^{-1},\qquad \inf\sigma(h)=-E .
$$
Here $1/2<E\le2$. A hydrogen ground orbital at one nucleus gives the strict lower bound on $E$. The upper bound follows by writing $h$ as the average of the two charge-two hydrogen operators. We use the standard ground-state facts for Coulomb Schrödinger operators. The negative spectral bottom is an isolated eigenvalue with positive normalized eigenfunction $\phi$, simple by positivity improvement. Indeed the potentials are relatively compact with respect to the free resolvent by local $L^2$ integrability and decay (truncate, using $H^2\hookrightarrow L^\infty$ in dimension three). The Coulomb singularities are infinitesimally operator bounded by Hardy's inequality, so $\phi\in H^2$. Positivity improvement follows from the positive free heat kernel and the attractive potential by truncation. Thus $\phi$ is axially symmetric and even across the midplane.

Let $P$ project onto $\phi$, acting as the identity on spin. For any electron pair, weighted Cauchy–Schwarz in the two spatial variables gives
$$
 \frac1{|x_i-x_j|}\ \ge\ c P_iP_j,\qquad
 c=\left(2\int |x|^2|\phi(x)|^2\,dx\right)^{-1/2}.                 \tag{2}
$$
Indeed the mean separation under the product law is bounded by the root mean square on the right before inversion. When no such estimate is needed one may simply use $c=0$.

Suppose $h$ on the complement of the ground orbital is bounded below by $-F$, where $F\ge1/2$. For $n=2,3$ the occupation $j$ of $P$ is at most two by antisymmetry. The electronic Hamiltonian including nuclear repulsion is bounded below, on taking the minimum over $j=0,1,2$, by
$$
             -jE-(n-j)F+c\binom{j}{2}+\frac1R .
$$
This is an operator comparison with a polynomial in the occupation, since $\sum_{i<j}P_iP_j=\binom{\sum_i P_i}{2}$. It therefore suffices to show
$$
 \max(3F,E+2F,2E+F-c)\le 1.99+\frac1R .                            \tag{3}
$$
The bounds for $n=2$ then gain $F\ge1/2$. Alternatively a bound $E\le G$ with $G\ge1/2$ and $3G\le1.99+1/R$ works by itself.

For the complement in the even subspace of reflection across the midplane we can always use $1/2$ as $F$. Indeed on the codimension-one subspace orthogonal to the sum of the two charge-two ground orbitals, an even function is orthogonal to each. Both charge-two operators have their second spatial energy at $-1/2$. Apply the min–max principle. Compare the inversion-even argument in [Energy and Radius Estimates for Molecules, Lemma 4.1](https://publikationen.bibliothek.kit.edu/1000199233/196649936#page=18), in different units. We will bound the entire reflection-odd subspace separately.

## 2. A certificate in prolate coordinates

Put $a=R/2$, $\xi=(r_1+r_2)/R\ge1$, $\eta=(r_1-r_2)/R\in[-1,1]$ and let $\varphi$ be the azimuth. The volume element is $a^3(\xi^2-\eta^2)d\xi\,d\eta\,d\varphi$. For a test energy $-D<0$ set $s^2=R^2D/2$. In the flat coordinate measure, the quadratic form of $h+D$ divided by $a/2$ is the sum of the radial and angular forms
$$
 \begin{split}
 \mathcal R&=-\partial_\xi((\xi^2-1)\partial_\xi)+s^2\xi^2-2R\xi,\\
 \mathcal A&=-\partial_\eta((1-\eta^2)\partial_\eta)-s^2\eta^2
 \end{split}                                                       \tag{4}
$$
and the nonnegative azimuthal energy with weight $(\xi^2-1)^{-1}+(1-\eta^2)^{-1}$. These formulas follow by differentiating the cylindrical radius $a\sqrt{(\xi^2-1)(1-\eta^2)}$ and height $\pm a\xi\eta$, and using $r_1^{-1}+r_2^{-1}=2\xi/[a(\xi^2-\eta^2)]$.

The lower bounds can first be checked away from the coordinate axis. Such tests are a form core since a logarithmic cutoff between cylindrical radii $\epsilon^2$ and $\epsilon$ has gradient energy $O(1/|\log\epsilon|)$ on bounded regions. The angular derivative form is that of axisymmetric functions on the unit sphere in the height coordinate. In particular its unperturbed eigenbasis is given by the Legendre polynomials, with eigenvalues $j(j+1)$. Reflection in the midplane is $\eta\mapsto-\eta$.

**Radial test.** To handle all separations in an interval $[l,r]$, replace $R$ by $r$ in the negative term of (4), keeping $s>0$ fixed. Choose
$$
 \gamma=r/s-1\in[0,1],\qquad 0\le\beta\le1,\qquad
 z(\xi)=e^{-s\xi}(\xi+\beta)^\gamma .
$$
Then $\mathcal R$ is bounded below by
$$
 d=\min\left(s^2-2s\gamma-\frac{2\gamma}{1+\beta},\
            s^2-2s\gamma\beta-\gamma(1+\gamma)\right).            \tag{5}
$$
Indeed, the form minus the multiplier $(\mathcal R z)/z$ is nonnegative by integration by parts, with remainder $\int(\xi^2-1)z^2|(f/z)'|^2\,d\xi$ on a test $f$. After replacing $R$ by $r$ the multiplier is
$$
 s^2-2s\gamma\frac{\beta\xi+1}{\xi+\beta}
       -\frac{2\gamma\xi}{\xi+\beta}
       +\gamma(1-\gamma)\frac{\xi^2-1}{(\xi+\beta)^2}.
$$
This is concave in $(\xi+\beta)^{-1}$ since its quadratic coefficient is $\gamma(1-\gamma)(\beta^2-1)$. The endpoint values give (5).

**Angular test.** For parity $h_0=0$ or $1$, keep normalized Legendre modes $j=h_0,h_0+2,\ldots,h_0+6$ and use a fifth coordinate for the norm of the entire tail starting at $J=h_0+8$. A lower bound for $d+\mathcal A$ follows by testing positivity of the real symmetric tridiagonal matrix with entries

- diagonal $d+j(j+1)-s^2\big((j+1)^2/[(2j+1)(2j+3)]+j^2/[(2j+1)(2j-1)]\big)$ for $j<J$,
- final diagonal $d+J(J+1)-s^2$,
- negative adjacent entries, with square $s^4(j-1)^2 j^2/[(2j-1)^2(2j-3)(2j+1)]$ between modes $j-2,j$, including $j=J$.

Indeed multiplication by $\eta$ couples $j$ to $j+1$ with coefficient $(j+1)/\sqrt{(2j+1)(2j+3)}$ and to $j-1$ with the transposed coefficient. Use absolute values of the retained coefficients, $\eta^2\le1$ on the tail, and bound the coefficient of mode $J$ by the tail norm. The test can use any smaller $d$ and larger $s^2$ in the angular part.

Success gives energy at least $-2s^2/R^2\ge-2s^2/l^2$ for the corresponding parity. Use even parity for an upper bound $G$ on $E$ and odd parity for the additional bound needed for $F$. Both parity tests can use different values of $s$.

## 3. Controlling the moment of the ground orbital

In this section put $u=R^2 E/2$, so the *exact* separated operators have $s^2=u$ and the actual $R$ in (4). Let $\alpha$ be the lowest angular eigenvalue and $Y$ the positive angular ground state, normalized in $d\eta$. The regular sphere problem gives a simple, even ground state. Then
$$
 \phi=f(\xi)Y(\eta),\qquad
 -((\xi^2-1)f')'+(u\xi^2-2R\xi+\alpha)f=0                        \tag{6}
$$
up to a normalization, with $f>0$.

Here are domain details for the separation. The radial form $\mathcal R+\alpha$ is nonnegative on compact interior tests by using their products with $Y$ in $h+E$. This extends to the space with finite
$\int_1^\infty[(1+\xi^2)|f|^2+(\xi^2-1)|f'|^2]\,d\xi$
by cutoff at infinity and logarithmic cutoff at one after truncating function values. The physical ground state has finite corresponding form integrals in flat measure. At bounded $\xi$ use its boundedness, at infinity the physical volume weight, and for derivatives use finite kinetic energy. Splitting the zero form of $h+E$ into $\mathcal R+\alpha$ and $\mathcal A-\alpha$, both nonnegative, forces membership in the angular ground space and the radial equation. In particular $(\xi^2-1)f'$ tends to zero at one by (6) and finite derivative energy, since a nonzero limit would give a divergent integral.

Write $\nu=\int\eta^2 Y^2\,d\eta$. For $u<9$ we have
$$
 \nu\le \min\left(1,\frac13+\frac{16u}{270(1-u/9)^2}\right).      \tag{7}
$$
Indeed the constant trial function gives $\alpha\le-u/3$. Thus the angular derivative energy is at most $u(\nu-1/3)$. If $z_0$ is the norm of the nonconstant part of $Y$, then $6z_0^2\le u(\nu-1/3)$ by the even angular gap. On the other hand
$\nu-1/3\le (4/\sqrt{45})z_0+(2/3)z_0^2$
by expansion about the normalized constant, since the uniform variance of $\eta^2$ is $4/45$. Combining gives (7).

Take $0<w<\sqrt u$ with $w\le R-u/3$. For $g=e^{-w\xi}$ the quotient
$$
 (\mathcal R+\alpha)g/g=(u-w^2)\xi^2+(2w-2R)\xi+w^2+\alpha
$$
is nonpositive at one and eventually positive, with just one change from negative to positive in the interior. Indeed its integral against $fg$ is zero by (6) and the radial form identity. Moreover the derivative of
$(\xi^2-1)(f'g-fg')$
is this quotient times $fg$. The expression starts at zero and is therefore nonpositive throughout. This proves that $f/g$ is nonincreasing.

Let $m_j$ be the moment of $\xi^j$ with probability density $2w e^{-2w(\xi-1)}$ on $[1,\infty)$. Then
$$
 m_j=\sum_{i=0}^j\frac{j!}{(j-i)!}(2w)^{-i}.
$$
For any upper bound $v\le1$ on $\nu$ it follows that
$$
 \int |x|^2|\phi(x)|^2\,dx
 \le \frac{R^2}{4}\left(\frac{m_4-vm_2}{m_2-v}+v-1\right).          \tag{8}
$$
Indeed $|x|^2=a^2(\xi^2+\eta^2-1)$. Conditional on $\xi$ the mean of $\eta^2$ is at most $\nu$ since its law is weighted by $\xi^2-\eta^2$. The marginal density of $\xi$ is proportional to $(\xi^2-\nu)f^2$. Replacing $f$ by $g$ increases the mean of $\xi^2$ by the monotone likelihood ratio just proved, or by integrating the product of the opposite-signed differences of $\xi^2$ and $(f/g)^2$ over two independent copies. The resulting ratio $(m_4-\nu m_2)/(m_2-\nu)$ increases with $\nu$ because $m_4\ge m_2^2$. This gives (8).

## 4. Checking all distances

For $R\le1/5$, the crude estimate $E\le 2$ suffices. For $R\ge8$, the binding $E(R)$ is at most $E(8)$. Indeed place one centre at zero and the other on the third axis at height $R>8$. Reflect in the plane of height $(R+8)/2$. For any nonnegative $H^1$ test put the larger of its paired values on the side containing zero and the smaller on the other side. The two traces agree on the plane. The max and min gradient formulas show that this operation preserves kinetic energy as well as norm. After moving the upper centre to height 8, sorting the paired values increases or preserves each Coulomb integral. Both centres now lie on the preferred side and the two weights for the moved centre have been exchanged. Taking the infimum proves the claim, since the modulus can only lower the energy. The even test at $R=8$ gives
$$
                 3E(8)\le 8589934592/4562298027 < 1.99.
$$

On the remaining interval, [check.py](check.py) starts at $[1/5,8]$ and bisects any interval whose test has not succeeded. Here is the full decision rule for $[l,r]$. Write $T=1.99+1/r$. Obtain passing even and, as needed, odd tests with parameters $s_g,s_o$. Use
$$
 G=\min(2,2s_g^2/l^2),\qquad F=\max(1/2,\min(G,2s_o^2/l^2)).
$$
The extra minimum with $G$ is valid because $h\ge-G$ on the whole space. If $3G\le T$ the interval passes immediately. Otherwise require $G+2F\le T$, which handles the first two terms of (3) since $F\le G$. The last term is automatic when $b=2G+F-T\le0$.

For $b>0$, set $L=(T-F)/2$. The alternative $E\le L$ suffices already, so assume $E>L$. We require
$$
 0<U_- = l^2 L/2 < u \le U_+ = r^2G/2 <9 .
$$
Here the two middle comparisons follow from the assumption and the bound on $E$. Use
$$
 w=\min\left(l-U_+/3,\frac{\lfloor 10^7\sqrt{U_-}\rfloor}{10^7}\right)
$$
and require $w>0$. This satisfies the strict comparison condition in §3. Use (7) at $U_+$ for $v$ and (8) with $r$ in place of $R$ for a bound $A$ on the moment. The final test $2Ab^2\le1$ implies $c\ge b$ in (2), proving (3).

All calculations use integers and rational numbers. The search in `sigma_sq` chooses $\gamma=j/m$ with $m=65536$ and $0\le j\le m$. Only the successful final test matters, verified again without any assumption of monotonicity. For $s=r/(1+\gamma)$ the choice of $\beta$ rounds down the positive root of
$$
           2s\beta^2+(1+\gamma)\beta+\gamma-1-2s=0
$$
to the grid of step $1/m$ by integer square root. This is a way to balance the two endpoints in (5). The code checks the range of $\beta$ directly. With scale $10^7$ it rounds the common $s^2$ down and the subtractions in (5) up, taking the smaller of the two integer lower bounds. For the angular test it uses $\lfloor 10^7 s^2\rfloor+1$ as an upper bound on the scaled $s^2$. The pivots of the scaled matrix are tested by subtracting each squared off-diagonal entry divided by the last pivot from the new diagonal. The variables `prev,cur` hold the denominator and numerator of the previous positive pivot.

The run certifies 795 intervals, of which 14 use only the ground bound, 8 the complementary bound with $b\le0$, and 773 the moment test. See [results.txt](results.txt). This proves (1) at every clamped separation. Integrating the inequalities in the nuclear variables and adding the nonnegative proton kinetic form proves them also for the stated masses and spin statistics.

## 5. The remaining small systems

[Qingyun Qian, submission #5642](https://github.com/OpenRSI-Foundation/physics-commons/issues/5642) already proved the strict hydrogen inequality for the one-minority sectors. We give the short argument for one proton from the [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/f27745b9685411ca155b8b6db626ff94cd62a3b2/problems/PC-090676-result/proof.md) and an independent two-variable verification using Qian’s vector field for one electron and at least three protons. This lets the entire milestone be checked here. Qian's constant in that latter range is stronger than needed.

With one proton, two electrons have energy at least $-2/3$. Indeed the charge-one hydrogen ground product costs $-1$ and the orthogonal spatial complement has an extra cost at least $3/8$. The repulsion dominates $1/3$ times the spatial ground-product projection by weighted Cauchy–Schwarz as in (2), since the mean distance is at most twice the $1s$ mean radius $3/2$. For $n\ge3$ electrons, Pauli filling gives at once $-1-(n-2)/8$ as a lower bound.

With one electron and two protons we have $E_{1,2}\ge-0.99$ from (3) and $F\ge1/2$. Where we used the shortcut $3G\le1.99+1/R$, we also have $G+1\le 3G$.

With one electron and $p\ge3$ protons, take $U=6/5$ and
$$
      a(r)=\frac{1}{1+(r/U)^2},\qquad
      q(r)=\frac{a(r)^2}{2}+\frac{r a(r)(1+a(r))}{U^2}.
$$
Use the field $\sum_j a(r_j)n_j$ with the notation of [three.md](three.md), §2, now summing over all nuclei. The same completion of the square bounds the binding cost by
$$
 \sum_j q(r_j)+\sum_{j<k}g(r_j,r_k,c_{jk}),\qquad
 g(r,s,c)=a(r)a(s)c-1/\sqrt{r^2+s^2-2rsc},
$$
where $c_{jk}=n_j\cdot n_k$. Indeed $(1-a)/r-a'/2+a^2/2=q$.

Take $0\le r\le s$. For $c\le0$, $g\le-1/(r+s)$. For $0\le c\le1$, we have $c\sqrt{r^2+s^2-2rsc}\le s$ by convexity of the squared distance in $r$ and the endpoint estimate $2c^2(1-c)\le1$. Hence
$$
             g\le-\frac{1-a(r)s a(s)}{\sqrt{r^2+s^2}}
$$
because $s a(s)\le U/2<1$. In particular $g\le0$ throughout. We verify
$$
                    q(r)+q(s)+2g\le0.98.                            \tag{9}
$$
This suffices since the total cost is the sum of $q(r_j)+q(r_k)+(p-1)g$ over pairs divided by $p-1$, giving $E_{1,p}\ge-0.49p$.

The last check in [check.py](check.py) bisects both coordinates on the compact square of $r/(U+r),s/(U+s)$. Equal radii always belong to a diagonal subsquare, so only squares with the first left endpoint at most the second are needed. Bound each $a$ by its value at the lower end of its interval and each $r a(r)$ by the value at the point closest to $U$ in its interval, using monotonicity on either side of $U$. These give upper bounds on both $q$'s and on $a(r)s a(s)$. If the excess of the two upper bounds on $q$ over $0.98$ is nonpositive the square passes. Otherwise use the two bounds on $g$ above with the upper radii in the denominators and the upper bound on the product in the numerator, squaring the second comparison of nonnegative quantities. Squares touching infinity may pass only by the first, nonpositive-excess test. All 399 accepted squares are checked in rational arithmetic.

Together with (1), [the three-proton estimate (T1)](three.md), and positivity when one species is absent, this proves
$$
       E_{n,p}\ge -\frac{199}{400}(n+p-1)>(n+p-1)E_a
                   \qquad(3\le n+p\le5).
$$
