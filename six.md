# A finite extension for the global constant

For **six particles** the following weaker bounds suffice to improve the coefficient with one particle subtracted.
$$
            E_{4,2}\ge-16/5,\qquad
            E_{3,3}\ge-279/80,\qquad
            E_{2,4}\ge-776/225.                                  \tag{S1}
$$
With the one-minority estimates in [proof.md](proof.md), §5, this gives a cost at most $3.4875$ throughout this size. These bounds do not establish the strict hydrogen inequality for six particles.

## 1. Averaging over subsets of nuclei

Write $T$ for electron kinetic energy, $V$ for the attractive potential including its sign, $W$ for electron repulsion and $U$ for proton repulsion. Clamp the $p$ protons. Choose a uniformly random subset of $k\ge2$ of them. Scale all coordinates, including the electronic coordinates, by $p/k$. In the new coordinates use the $k$-proton Hamiltonian with repulsions modified to
$$
          \frac{k}{p}W + \frac{p-1}{k-1} U_{\rm subset}.
$$
After pulling back by unitary dilation and multiplying its average by $(p/k)^2$ one recovers the full original Hamiltonian. Indeed kinetic energy scales by $(k/p)^2$ and every Coulomb term by $k/p$. The probabilities of retaining a particular nucleus and a particular pair are $k/p$ and $k(k-1)/(p(p-1))$ respectively.

For $(n,p)=(2,4)$ take $k=3$. Repeat [three.md](three.md) with $3W/4$ and $3U/2$. Multiply the scalar split (T2) by $3/4$, so $C$ becomes $249/848$. In (T5) the term $-1/(2d_i)$ becomes $-3/(4d_i)$. Thus in (T6) the subtracted coefficient of $\delta_i$ becomes $9/8$ and the coefficient of $\delta_i^3$ becomes $3/8$. The field and derivative checks are unchanged. The build of [three.cpp](three.cpp) with `-DSIX` makes precisely these substitutions and checks the stronger bound $0.97$ in (T5). It allows $\lambda_i\le385$, giving $|J_i|\le578$. The same integer ranges suffice, since each scaled edge contribution is at most $M(16+579\cdot512^2)+1$ in absolute value and the sum including errors remains below $2^{60}$. In the 128-bit calculation each product with a squared radius numerator remains below $2^{110}$ and the sum below $2^{112}$. The 111830 certified cubes in [results_six.txt](results_six.txt) therefore give the last estimate in (S1) via $(4/3)^2\cdot2\cdot0.97=776/225$.

## 2. Two spatial orbitals

For the first two sectors use $k=2$. In the scaled two-proton problem at separation $R$ we require binding costs at most $16/5$ and $31/20$ respectively, with repulsions $2W/p+(p-1)/R$. The first target follows with the ground orbital alone. For the second we also use the lowest odd orbital.

Use the notation of [proof.md](proof.md), §§1–3. The second spatial energy **in each parity** is at least $-1/2$. The odd analogue of the even argument uses orthogonality to the difference of the two charge-two ground orbitals. Thus in addition to the even ground $\phi_g$ we need retain at most one odd spatial eigenstate $\phi_o$, present only if its energy lies strictly below $-1/2$. When present, it is the simple positive ground state in the upper half-space with Dirichlet condition on the midplane, extended oddly and normalized. Positivity improvement follows as in the full space using the positive Dirichlet heat kernel of a half-space. In particular it is axially symmetric and satisfies the same separation argument with angular ground state in the odd sector. Equivalently one works on the half-sphere with zero equatorial trace. All other spatial states orthogonal to the retained orbitals have energy at least $-1/2$.

Let $P$ denote the ground projection and $Q$ the projection on all retained spatial orbitals, again acting as identities on spin. For upper bounds $M_g,M_o$ on the moments $\int |x|^2|\phi_{g,o}|^2$, put
$$
 c_g=(2M_g)^{-1/2},\qquad c_Q=\frac1{2\sqrt{\max(M_g,M_o)}}.
$$
For an absent odd state any nonnegative $M_o$ can be used. The pair repulsion dominates each of $c_gP_iP_j$ and $c_Q Q_iQ_j$. The first estimate is (2). For the second note that the compression of $|x|^2$ to $Q$ is diagonal by parity. Every unit vector in the two-particle range therefore has mean distance at most $2\sqrt{\max(M_g,M_o)}$, using the triangle inequality and Cauchy–Schwarz. Taking the supremum of the squared overlap with such vectors in the weighted Cauchy–Schwarz inequality proves the claim.

Let $G,F$ be the two binding bounds from the even and odd tests of [proof.md](proof.md), §4. For three electrons use a convex combination of the two repulsion bounds with weights $z,1-z$. At occupations $i,j$ of the ground and odd orbitals, $0\le i,j\le2$, $i+j\le3$, it suffices to check
$$
 iG+jF+\frac{3-i-j}{2}
 -\frac2p\left(z c_g\binom i2+(1-z)c_Q\binom{i+j}2\right)
                    \le \frac{31}{20}+\frac{p-1}{R}.             \tag{S2}
$$
This follows by the occupation-polynomial argument from §1 of the two-proton proof. If the odd orbital is absent, only $j=0$ is needed.

## 3. Moment estimates and verification

For either retained orbital write $u=R^2 E/2$ with its own positive binding $E$, and $\alpha$ for its parity's lowest angular eigenvalue. The comparison with $\exp(-w\xi)$ leading to (8) needs $0<w<\sqrt u$ and $w\le R-(u+\alpha)/2$, by evaluation at $\xi=1$.

* In the even case $\alpha\le-u/3$ as before. Also $\alpha\le-u+2\sqrt u$ by the trial $\exp(\sqrt u\,\eta)$ in the full angular space, since the overall minimum is even and the operator quotient is $-u+2\sqrt u\,\eta$. The hydrogen trial at one centre gives $E\ge1/2+(1-(1+R)e^{-2R})/R>1/2+1/(1+R)$ by integrating its radial density using Newton's theorem and using $e^R>1+R$.
* In the odd case $\alpha\le2-3u/5$ by the trial $\eta$. The trial $\sinh(\sqrt u\,\eta)$ gives $\alpha\le-u+2\sqrt u+2$, using $x\coth x\le1+|x|$. We have $E>1/2$ by the retention rule. To replace (7), the normalized odd Legendre mode of degree one has mean $3/5$ and variance $12/175$ for $\eta^2$. The next odd derivative eigenvalue is $12$, giving a gap of 10. Thus for the norm $z_0$ of the orthogonal remainder,
$$
 10z_0^2\le u(\nu-3/5),\qquad
 \nu-3/5\le 2\sqrt{12/175}\,z_0+(2/5)z_0^2.
$$
Consequently $\nu\le3/5+(48/1750)u/(1-u/25)^2$ for $u<25$.

[The script](six.py) uses the same radial and angular tests as [check.py](check.py), retaining twelve modes of each parity instead of four before bounding the tail. On $[l,r]$ put $U_+=r^2G/2$ or $r^2F/2$ respectively and let $q$ bound $\sqrt{U_+}$ from above. The even choice of $w$ is the smaller of
$$
 l\sqrt{(1/2+1/(1+r))/2},\qquad
 \max(l-U_+/3,l-q).
$$
For odd parity use the smaller of $l/2$ and $\max(l-1-U_+/5,l-1-q)$. Require $w>0$. Use the appropriate moment bound on $\nu$ at $U_+$ if applicable, always taking the minimum with 1. Formula (8) then gives the two $M$'s. Square roots for $w,c_g,c_Q$ are rounded down on the grid $10^{-7}$, with the upper bound $q$ obtained by rounding down and adding one grid step.

The tests cover $[1/5,80]$ by bisection. The crude $E\le2$ and the even test at 80 followed by polarization cover the two ends exactly as in [proof.md](proof.md), §4. Each interval uses the smaller nuclear repulsion $(p-1)/r$. Before trying (S2) at $z=0,1/20,\ldots,1$, the code tries the simpler upper bounds $nG$, $2G+(n-2)F$ and $\max(G+(n-1)F,2G+(n-2)F-2c_g/p)$ for the cost excluding nuclear repulsion. These apply to both electron counts by Pauli occupancy and $G\ge F$. The verification covers 67 intervals for four electrons and 528 for three electrons. After the dilation of §1 this proves the remaining two estimates in (S1).
