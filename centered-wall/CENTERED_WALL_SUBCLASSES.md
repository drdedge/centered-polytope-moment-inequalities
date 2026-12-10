# Partial results for the centered three-dimensional facet wall

Let \(K\) be a full-dimensional compact convex body, \(F\) a facet of positive area, and \(g\) an affine function with zero volume mean. Write \(z\) for distance from the supporting plane of \(F\), \(m=\mathbb E_K z\), \(L=\max_K z\), \(A=|F|\) and \(V=|K|\). We consider
\[
m\int_F g^2\,dA\ \le\ \tfrac32\int_K g^2\,dV. \tag{1}
\]
This is the normalized wall \(3H_F\mathbb E_F g^2\le(3/2)\mathbb E_K g^2\), since \(3H_F=mA/V\). The normalization and the ratio are invariant under invertible affine coordinate changes with the facet and test transformed together.

## A depth criterion for arbitrary bodies

Choose \(x_*\in K\) at depth \(L\). By the divergence theorem and centering,
\[
\int_{\partial K} (x-x_*)\cdot n(x)\,g(x)^2\,dA
=\int_K \big(5g(x)^2-2g(x_*)g(x)\big)\,dV=5\int_K g^2\,dV .
\]
At every regular boundary point the normal factor is nonnegative, and on \(F\) it equals \(L\). Thus (1) holds whenever \(m/L\le 3/10\), equivalently \(\max_K(z/m)\ge10/3\). A pyramid with base \(F\) has \(m/L=1/4\) and its centered wall ratio equals \(5/4\) for every nonzero centered affine test, since its other boundary generators pass through its apex.

## Facets whose centroid reflection lies in the body

Write \(c\) for the volume centroid. If \(2c-F\subset K\), then (1) holds for every centered affine test. In particular it holds at every facet of every centrally symmetric convex body, without hypotheses on the shapes, orientations or centroids of intermediate slices. For a polytope, membership of the reflected base vertices suffices.

Translate \(c\) to the origin and put \(F'=-F\). The parallel planes of \(F,F'\) are \(2m\) apart. We construct an area-preserving map \(T:F\to F'\) such that the interpolation \(T_u(x)=(1-u)x+uT(x)\) is injective and has planar area Jacobian at least one for each \(0<u<1\). The convex hull of \(F,F'\) lies in \(K\).

To construct \(T\), use the same two orthonormal horizontal axes on both planes. Let \(l(s),l'(s)\) be the lengths of the vertical intervals over the first horizontal coordinate \(s\) in \(F,F'\), respectively; here the prime labels the opposite face. Match their increasing cumulative areas. The resulting increasing map \(s\mapsto\tau(s)\) satisfies \(d\tau/ds=l(s)/l'(\tau(s))=:a>0\) on the interiors of the projected intervals, since both length functions there are positive and continuous. Send the vertical interval above \(s\) increasingly and affinely onto that above \(\tau(s)\), with slope \(b=l'(\tau(s))/l(s)=1/a\). This gives the required area-preserving map. For \(T_u\) the first horizontal coordinate remains strictly increasing as a function of \(s\), and its vertical intervals have positive slope. Successive one-dimensional changes of variables give Jacobian
\[
((1-u)+ua)((1-u)+ub)=1+u(1-u)(a+a^{-1}-2)\ge1 .
\]
Endpoints of horizontal projections and interval boundaries have zero planar measure.

Integrate \(g^2\) over these interpolated subsets at heights \(2mu\). Affinity of \(g\) and the Jacobian bound give
\[
\int_K g^2\ge
\frac{2m}{3}\int_F\big(g(x)^2+g(x)g(Tx)+g(Tx)^2\big)\,dA .
\]
Area preservation and \(g(-x)=-g(x)\) imply \(\int_F g(Tx)^2=\int_F g(x)^2\). Cauchy–Schwarz bounds the mixed integral below by \(-\int_F g(x)^2\), proving (1). A cube with \(g\) in the normal direction attains equality.

## Homothetic slices with an affine path of centroids

Suppose all nonempty interior slices parallel to \(F\) are translates of nonnegative dilates of a fixed planar convex body, in the same orientation, and their centroids are affine in depth. This includes arbitrary nonlinear concave scale profiles and shear by any affine function of depth. Shear away the centroid path. With \(T=z/m\) and density \(p\), \(\mathbb E T=1\) and \(p(0)=mA/V\). Let \(Y\) be uniform on the base, expressed relative to its centroid. A uniform point of \(K\) has conditional transverse coordinate \(r(t)Y\), where \(r(t)^2=p(t)/p(0)\). Every centered affine test decomposes as
\[
g=d(T-1)+r(T)\ell(Y),
\]
where \(\ell\) is linear and \(\mathbb E\ell(Y)=0\). The two components are orthogonal both under the volume law and on the base. The normal component obeys (1) by the fixed-endpoint theorem (Paper B, A3). Directly, every nonzero transverse component has wall ratio
\[
\frac{p(0)}{\int p(t)r(t)^2\,dt}=\frac{p(0)^2}{\int p(t)^2\,dt}\le \frac{81}{64}<\frac32 .
\]
Indeed \(p(0)\le3/4\) by the endpoint bound for square-root-concave marginals. For \(v(t)=(1-t/3)_+\), one has \(\int_0^\infty v^2=1\) and \(\int p v\ge1-\mathbb ET/3=2/3\). Cauchy–Schwarz gives \(\int p^2\ge4/9\).

In fact, the sharp transverse wall coefficient for arbitrary homothetic concave profiles is \(\frac54\) (attained at a cone). Normalize depth to \([0,1]\) and write the nonnegative concave scale as \(a(u)\) with \(a(0)=1\). Putting \(A=\int_0^1 a^2\,du\), \(B=\int_0^1 u a^2\,du\), and \(J=\int_0^1 a^4\,du\), the transverse ratio equals \(B/(AJ)\). Since \(a(u)\ge 1-u\) by concavity, \(A\ge 1/3\), so there is a unique \(r\ge 0\) such that \(a_*(u)=1-u+ru\) satisfies \(A_*=\int_0^1 a_*^2\,du=(1+r+r^2)/3=A\). If \(r\ge 1\), then \(A\ge 1\) and Cauchy–Schwarz gives \(J\ge A^2\ge A\), while Paper B's endpoint lemma yields \(B/A^2=p(0)\le 3/4\), whence \(B/(AJ)\le B/A^2\le 3/4<5/4\). If \(r<1\), concavity of \(a\) forces \((a-a_*)/u\) to be nonincreasing, so \(d=a^2-a_*^2\) has zero integral and sign pattern \(+,-\) (allowing zero intervals). Testing \(u\) gives \(B\le B_*:=\int_0^1 u a_*^2\,du\), and because \(a_*^2\) decreases on \([0,1]\),
\[
J-J_*=\int_0^1 d^2\,du+2\int_0^1 a_*^2 d\,du\ge 0,
\]
where \(J_*=\int_0^1 a_*^4\,du\). Thus \(B/(AJ)\le B_*/(A_*J_*)\). For the linear frustum \(a_*(u)=1-u+ru\), this ratio equals
\[
\frac{5(1+2r+3r^2)}
{4(1+r+r^2)(1+r+r^2+r^3+r^4)}\le \frac54 .
\]
Subtracting its numerator divided by five from the denominator divided by four yields \(3r^3+3r^4+2r^5+r^6\ge 0\), with equality at the cone \(r=0\). Combining the orthogonal normal and transverse blocks proves (1) with constant \(\frac32\) for every centered affine test; equality for a nonzero test requires a uniform depth profile and a pure depth test (a sheared prism).

## Prismatoids with independently tapering parallel sides

Suppose \(K\) is the convex hull of its base parallelogram and an upper parallelogram in a parallel plane with corresponding sides parallel. An upper interval or point is allowed. An affine map and a shear take the slices at height \(0\le u\le1\) to centered rectangles with half-widths \(w_r(u)=1-u+ru\) and \(w_s(u)=1-u+su\), where \(r,s\ge0\) are independent. These slices are generally nonhomothetic.

Put \(A_0=\int_0^1 w_rw_s\,du,\ B_0=\int_0^1 u w_rw_s\,du,\ J=\int_0^1 w_r^3w_s\,du\). Then the mean depth is \(B_0/A_0\). Depth minus its mean and the two transverse coordinates are mutually orthogonal on the facet and in the volume, by symmetry. A3 proves (1) on the depth component. For the first transverse component (1) is \(3A_0J-2B_0\ge0\), since the base variance in that coordinate is \(1/3\) and the conditional variance at \(u\) is \(w_r(u)^2/3\). For the other transverse component exchange \(r,s\).

The coefficient rows of \(120(3A_0J-2B_0)\) in increasing powers of \(r\), with columns in increasing powers of \(s\), are

| Power of \(r\) | constant | \(s\) | \(s^2\) |
|---|---:|---:|---:|
| 0 | 4 | −2 | 3 |
| 1 | 10 | −12 | 12 |
| 2 | 21 | 48 | 21 |
| 3 | 12 | 48 | 30 |
| 4 | 3 | 18 | 24 |

The first two quadratics have positive leading coefficients and negative discriminant. All coefficients in the other rows are positive. Both transverse inequalities are strict. Equality in (1) for a nonzero test requires equality in A3 and a pure depth test. A3 equality requires a uniform depth law; the product of the two nonnegative affine widths is constant exactly when \(r=s=1\). The lower base of a prism and its depth direction attain equality.

## Independent nonlinear tapers in two transverse directions

The rectangle result extends to every convex body whose sections are rectangles of fixed side directions with arbitrary widths and an affine centroid path. More generally each section can be obtained from one planar template by translation and scaling along two fixed axes, provided its centroid path is affine and the template has zero mixed centered second moment in those coordinates. Examples include ellipses with fixed principal directions. Convexity of the body remains a hypothesis. Width in either fixed coordinate is concave as a function of section depth, because the intermediate section contains the Minkowski combination of the endpoint sections. After an affine change of transverse coordinates, shear and normalization, write the two width factors as \(a(u),b(u)\) on \([0,1]\), with \(a(0)=b(0)=1\), both concave and nonnegative. Their endpoint values may vanish. Write \(A=\int ab,\ B=\int uab,\ J=\int a^3b\); these integrals are over \([0,1]\).

The conditional mean of a transverse linear coordinate is zero and its variance equals its template variance times the square of its width factor. The two transverse coordinates have zero conditional covariance by the hypothesis on the template. The normal component is controlled by A3. We show that the transverse ratio \(B/(AJ)\) is strictly below \(3/2\); exchanging \(a,b\) controls the other component.

*First comparison.* Match the area \(A=\int a_*b\) using \(a_*(u)=1-u+ru\). Since \(a(u)\ge1-u\) by concavity, this gives a unique \(r\ge0\). If \(r\ge1\), the \(b\,du/\int b\) average of \(a\) is at least one. Jensen gives \(J\ge A\) because the third moment under this probability law is at least the cube of its mean. Consequently \(B/(AJ)\le B/A^2\le3/4\). The last expression is the endpoint density of the mean-one rescaling of the original depth law; it is bounded by Paper B's endpoint lemma.

If \(r<1\), \(a_*\) is decreasing. The difference \(a-a_*\) is concave and vanishes at zero, so \((a-a_*)/u\) is nonincreasing for \(u>0\); its sign is positive then negative, allowing zero intervals or an identically zero difference. Its \(b\)-weighted integral is zero. Integration against increasing \(u\) gives \(B\le\int u a_*b\). By convexity of \(x^3\) for \(x\ge0\),
\[
J-\int a_*^3b\ \ge\ 3\int a_*^2 b(a-a_*)\ \ge\ 0 .
\]
The last inequality uses that \(a_*^2\) is decreasing. In each comparison one may subtract the test's value at the crossing, since the signed measure has total mass zero.

*Second comparison.* Match \(A=\int a_* b_*\) with \(b_*(u)=1-u+su,\ s\ge0\). Now \(a_*(b-b_*)\) has the same positive-then-negative sign pattern and integral zero. Testing against \(u\) and \(a_*^2\) gives
\[
\int u a_* b\le\int u a_* b_*,\qquad
\int a_*^3 b\ge\int a_*^3 b_* .
\]
Thus \(B/(AJ)\) is bounded by the first transverse ratio for the linear tapers \(a_*,b_*\), already proved strictly below \(3/2\).

Equality in the complete wall for a nonzero affine test therefore requires a pure depth test and constant section area by A3. If \(ab\) is constant, concavity at the midpoint of any two interior depths gives
\[
1\ \ge\ \frac{a(u)+a(v)}2\,\frac{a(u)^{-1}+a(v)^{-1}}2\ \ge\ 1.
\]
The second inequality forces \(a(u)=a(v)\). Both widths are constant, so the body is a sheared prism; its depth test attains equality.

## Tests vanishing at the base centroid

For both the homothetic and the two-width families, the transverse bounds above also control a two-dimensional subspace of tests when the slice centroid path is arbitrary. Let \(g\) be centered in the volume and vanish at the centroid of \(F\). Then \(\mathbb E_F g^2=\operatorname{Var}_F(g)\), and \(\mathbb E_K g^2\ge\mathbb E_K[\operatorname{Var}(g\mid T)]\). Translation of a slice does not affect its conditional variance. The homothetic ratio bound \(81/64\), or the strict two-width ratio bound \(3/2\) by summing the decorrelated axes, immediately gives (1). Centering and vanishing at the base centroid are two independent linear conditions on the four coefficients of an affine function, since the volume centroid has strictly positive depth. This argument leaves open tests that do not vanish at the base centroid when the centroid path is nonlinear.

## Equivalent two-dimensional formulation of the remaining problem

Choose a centered affine test \(g\) whose linear part is linearly independent of the depth gradient. Project \(K\) to the plane with affine coordinates \((t,y)=(z/m,g)\). The lengths \(w(t,y)\) of the one-dimensional fibers, measured in any fixed linear fiber coordinate, are concave and nonnegative on their convex support \(D\). This follows by taking Minkowski combinations of the intervals over two points. Volume and depth-slice integrals use the same constant Jacobian after passing to \(dt\,dy\) and the normalized depth trace. The normalizations are \(\int_D(t-1)w=\int_D y w=0\). Inequality (1) is exactly
\[
2\int_{\{y:(0,y)\in D\}}y^2 w(0,y)\,dy
\ \le\ 3\int_D y^2w(t,y)\,dt\,dy .
\]
Here \(w(0,\cdot)\) is the boundary trace on the supporting line. Conversely any compact convex \(D\subset\{t\ge0\}\) and upper-semicontinuous nonnegative concave \(w\) with positive integrated boundary trace, positive integral and these normalizations yield the convex body \(\{(t,y,v):(t,y)\in D,\ |v|\le w(t,y)/2\}\) and test \(g=y\). Thus transverse variation has an exact planar formulation; the unrestricted inequality remains open.

## Replay

Run `python -IBS verify_centered_wall_subclasses.py` in this directory. The checker derives the bivariate polynomial from the slice integrals by exact finite interpolation, checks the two linear-family formulas, tests the nonlinear two-width comparison on 1,600 ordered pairs of exact piecewise-linear profiles, and verifies both the sharp $\frac{5}{4}$ homothetic transverse bound and exact rational matched $a \mapsto a_*$ comparison pairs ($r \ge 1$ and $r < 1$).

The standalone replay checked 1,600 ordered pairs of exact piecewise-linear tapers (1,473 via Jensen and 127 via two successive affine comparisons) and exact homothetic comparison instances across both $r \ge 1$ and $r < 1$.
