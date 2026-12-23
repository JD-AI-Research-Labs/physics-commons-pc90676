# Three protons at arbitrary positions

We prove in Hartree units, without using the Pauli principle, that
$$
                        E_{2,3}\ge -1.98 .                           \tag{T1}
$$
The estimate is uniform over clamped positions. Averaging over the nuclear variables and adding the proton kinetic form then gives the same estimate with moving protons.

There are two ingredients. First the electron repulsion provides a one-body term measured from the midpoint of the closest pair of nuclei. Second we construct a vector field with coefficients depending jointly on all three distances to the nuclei. This gives a three-variable certificate after eliminating the angles by affine bounds. A reproducible integer check covers the whole domain, including the limits of zero and infinite distances.

## 1. Splitting the electron repulsion

For $a=53/25$ and $C=83/(100a)=83/212$, put
$$
            f(r)=C\,\frac{a^2-r^2}{a^2+r^2}.
$$
With any origin,
$$
            \frac1{|x-y|}\ge f(|x|)+f(|y|).                        \tag{T2}
$$
By the triangle inequality it suffices to show
$$
  \frac{83}{100}\,\frac{2s(1-p^2)}{s^2+(1-p)^2}\le1,
   \qquad s=(|x|+|y|)/a,\quad p=|x||y|/a^2.
$$
Only $p<1$ needs consideration. If $p\le0.18$, the fraction is at most $1+p$. Otherwise $s\ge2\sqrt p\ge1-p$, so the fraction is largest at $s=2\sqrt p$ and is bounded by the maximum of $4\sqrt p(1-p)/(1+p)$. Differentiation gives its maximizing $p=\sqrt5-2\in(0.236,0.237)$. The estimate follows from $0.83^2\cdot16\cdot0.237\cdot0.764^2<1.236^2$.

Let $y_0,y_1$ be a closest proton pair, take their midpoint as the origin and write $y_2$ for the remaining proton. The indices on three-vectors are cyclic modulo three. Write
$$
 r_i=|x-y_i|,\quad n_i=(x-y_i)/r_i,\quad
 d_i=|y_i-y_{i+1}|,\quad c_i=n_i\cdot n_{i+1}.
$$
We will prove
$$
 -\tfrac12\Delta-\sum_i\frac1{r_i}+\sum_i\frac1{2d_i}+f(|x|)
                   \ge -0.99.                                    \tag{T3}
$$
Adding two copies gives (T1) by (T2).

## 2. A vector field

Set $b=33/20$ and compactify each coordinate by $t_i=r_i/(b+r_i)$. Put
$$
 F(x)=\sum_i v_i n_i,\qquad v_i=1-u_i(t),\qquad
 D_i=\frac{(1-t_i)^2}{b}\partial_{t_i}=\partial_{r_i}.
$$
The $u_i$ are tensor Bernstein polynomials of degree four in each coordinate. Their coefficient with own index zero vanishes. Thus $u_i/r_i$ is a polynomial as well. The other coefficients are the integers in [field.txt](field.txt) divided by $100000$, in this order.

* The first 100 are the coefficients of $u_0$ at $(i,j,k)$, with $1\le i\le4$ and $0\le j,k\le4$ in lexicographic order. The coefficient uses basis functions $\binom4i t_0^i(1-t_0)^{4-i}$ and their counterparts with $j,k$ on the other axes. Set $u_1(t_0,t_1,t_2)=u_0(t_1,t_0,t_2)$.
* The final 60 are the coefficients of $u_2$ at $(i,j,k)$, in lexicographic order of **$(k,i,j)$**, with $1\le k\le4$ and $0\le i\le j\le4$. Use the same value at $(j,i,k)$.

These numbers were chosen by numerical optimization on grids. Their origin is immaterial to the rigorous check. The field is bounded and smooth off the nuclei. Completing the square with $\nabla+F$ gives the form bound $-\Delta/2\ge(\operatorname{div}F-|F|^2)/2$. The computation on smooth compact tests off the nuclei suffices by the $H^1$ cutoff at points and Hardy's inequality. Define
$$
 \begin{split}
 H&=\sum_i\left(\frac{u_i}{r_i}+\frac{v_i^2+D_i u_i}{2}\right),\\
 A_i&=v_i v_{i+1}+\tfrac12(D_i u_{i+1}+D_{i+1}u_i).
 \end{split}                                                      \tag{T4}
$$
Since $\operatorname{div} n_i=2/r_i$, expansion shows that (T3) follows from
$$
         H+\sum_i\left(A_i c_i-\frac1{2d_i}\right)-f(|x|)
                              \le0.99 .                            \tag{T5}
$$
All four quantities in (T4) are polynomials of coordinate degrees at most eight.

## 3. Eliminating the angles

For any $\delta_i\ge0$ and $p\in[0,1]$ we have
$$
 \begin{split}
 -1/(2d_i)&\le -3\delta_i/4+\delta_i^3 d_i^2/4,\\
 -f(|x|)&\le C(1-4p+2p^2)+\frac{2Cp^2}{a^2}|x|^2 .
 \end{split}
$$
The first bound follows from $(\delta_i d_i-1)^2(\delta_i d_i+2)\ge0$. The second follows from $1/z\ge2p-p^2z$ at $z=1+|x|^2/a^2$. Since $d_0$ is shortest we may further add $\lambda_1(d_1^2-d_0^2)+\lambda_2(d_2^2-d_0^2)$ with arbitrary $\lambda_1,\lambda_2\ge0$. Choose
$$
 \begin{split}
 K&\ge C(1-4p+2p^2)-\tfrac34\sum_i\delta_i,\qquad
 B\ge Cp^2/(2a^2),\\
 J_i&\ge \delta_i^3/4+\lambda_i\quad(i=1,2),\\
 J_0&\ge \max\{\delta_0^3/4-\lambda_1-\lambda_2,\,-B-\min(J_1,J_2)\}.
 \end{split}                                                      \tag{T6}
$$
Then the left side in (T5) is bounded by
$$
 H+\sum_i A_i c_i + K+
 \sum_i J_i(r_i^2+r_{i+1}^2-2c_i r_i r_{i+1})
     + B(r_0^2+r_1^2+2c_0r_0r_1).                                  \tag{T7}
$$
Indeed the last parenthesis is $4|x|^2$. For fixed $c_i\in[-1,1]$ the quadratic part of (T7) is convex in each radius separately. This is precisely why the second restriction on $J_0$ appears. No joint convexity is needed.

## 4. Covering the unbounded region

By exchange of the first two labels assume $r_0\le r_1$. Also
$r_1-r_0\le d_0\le d_2\le r_0+r_2$, hence $r_1\le2r_0+r_2$. The checker starts on the entire unit cube of the $t_i$ and subdivides into eight equal subcubes as needed. It skips only cubes incompatible with these two inequalities, using comparisons of endpoints. On each remaining cube it tries one choice of parameters (T6), fixed for that cube.

Write $G=H+\sum_i A_i c_i$ with the $c_i$ held fixed. The coefficient check below gives the pointwise bounds
$$
            |\partial_{t_i}G|\le72,\qquad |\partial_{t_i}^2G|\le469.  \tag{T8}
$$
Consider a cube of side $h$ with coordinate intervals $[l_i,s_i]$. Where a coordinate occurs in the quadratic terms of (T7) we require $s_i<1$ and interpolate linearly **in $r_i$**. In the other coordinates interpolate in $t_i$, including endpoint 1 by polynomial extension. For every fixed choice of angles the quadratic part is thus bounded above by its tensor interpolant from the vertices. The same holds for $G$ up to the additive error
$$
        \frac{3\cdot469}{8} h^2
             +\sum_{i\text{ interpolated in }r_i}
                          \frac{18 h^2}{1-s_i}.                    \tag{T9}
$$
Indeed linear interpolation in $t_i$ alone has error at most $469h^2/8$. The weight on the upper endpoint changes from $w=(t_i-l_i)/h$ to $w(1-s_i)/(1-t_i)$ for linear interpolation in $r_i$. This changes the interpolated value by at most
$72h\cdot w(1-w)h/(1-t_i)$, as claimed. The one-coordinate errors add because the other interpolation operators preserve constants and have sup norm one. The argument allows arbitrary fixed cosines throughout each cube, independently of whether they would correspond to realizable configurations at the vertices.

At each vertex (T7) is affine in the individual $c_i$, so each can be maximized independently over $-1,1$. For the edge with $r=r_i$ and $s=r_{i+1}$, writing $B_i=B$ if $i=0$ and $B_i=0$ otherwise, the contribution is
$$
 \max\{ A_i+J_i(r-s)^2+B_i(r+s)^2,\
       -A_i+J_i(r+s)^2+B_i(r-s)^2\}.                              \tag{T10}
$$
If both quadratic coefficients vanish this is simply $|A_i|$, including at infinite radius. This proves that the vertex test with (T9) suffices for (T5).

## 5. Exact computation

[coefficients.py](coefficients.py) builds the controls of $(H,A_0,A_1,A_2)$ in the tensor Bernstein basis of degree eight with rational arithmetic. During polynomial operations the binomial factors are absorbed into the coefficients, so multiplication is convolution. Elevation by $k$ degrees multiplies by $(t+(1-t))^k$. For an own coordinate the quotient by $r$ shifts the index down once and divides by $b$ since $1/r=(1-t)/(bt)$. On a degree-four term of index $j$, the differentiated term under $D$ has degree five with entries $j/b$ at $j-1$ and $-(4-j)/b$ at $j$ in this convention. The script divides out the final binomial factors. For each coordinate the controls of the first and second partial derivatives in $t$ are now the once and twice differenced arrays times 8 and 56 respectively, by differentiation of the Bernstein basis. Bounding the sum of absolute values over the four components of every such control proves (T8).

[three.cpp](three.cpp) takes the scaled controls as input. The following details specify the rounding and the arithmetic ranges.

* Write $M=2^{30}$, $P=2^{20}$ and $N=2^{14}$. The control array is rounded down to multiples of $1/M$ in Python. Its scaled entries are checked to have magnitude at most $16M$. At each grid vertex of denominator $N$, each of the nine weights for a one-coordinate Bernstein average is rounded down to this same mesh, then the result of the average is truncated towards zero on the mesh. The sum of the rounded weights is at most one, so the stored values remain bounded by 16. Each coordinate evaluation adds at most $(9\cdot16+1)/M$ to the maximum error, comparing the approximate input first under rounded and then under exact weights. Thus the original rounding and the three averages together cost at most $436/M$ per component. The checker allows $500/M$ for each of the four components.
* The routine `chooseTest` uses floating point to suggest tangent points and multipliers for one cube. The subsequent integer routine `rational` checks $0\le p\le1$, $0\le\delta_i\le8$ on the $1/P$ grid and $0\le\lambda_i\le257$ on the $1/M$ grid. It computes (T6), rounding $K,B,J_i$ upwards to multiples of $1/M$. The correction from the multipliers and the subtraction of $3\delta_i/4$ are exact on this mesh. All acceptances depend only on integer tests of sufficient bounds for the chosen parameters. Success requires no property of the numerical optimizer or accuracy of floating-point functions.
* For every active edge, the code checks that the endpoint radii used in (T10) are at most 256. At vertex indices $i,j$ the radii have common denominator $20(N-i)(N-j)$ and numerators $33i(N-j)$ and $33j(N-i)$. The code takes the maximum in (T10) before rounding the result up. It adds the scaled sampling allowance and (T9) rounded up. The eight bounds must each be $\le990M/1000$. If this test fails even at side $1/N$, verification aborts.
* The signed 128-bit intermediates suffice. The Bernstein weight numerators are at most $N^8=2^{112}$, and the sums of products in the averages have absolute value at most $16M^2$. The numerators in (T6) for the scaled tangent coefficients are below $2^{102}$ in magnitude. For (T10) the common denominators and the two numerators of the radii are below $2^{34}$, and the squared sums are below $2^{70}$. After the maximum in (T6) each $|J_i|\le386$, and $0\le B\le1$. Thus the scaled numerators in (T10) have magnitudes below $2^{112}$. The radius check bounds each rounded edge contribution in magnitude by $M(16+387\cdot512^2)+1$, leaving the total and errors below $2^{60}$ in signed 64-bit storage. The cubes use integer indices between 0 and $N$, with the key for paired indices below $2^{29}$. All products in the endpoint exclusions are bounded by $3N^3$.

The run in [results_three.txt](results_three.txt) accepts 715155 cubes at depths 6 through 10, with all other branches excluded by geometry or subdivided. This establishes (T5) and hence (T1).
