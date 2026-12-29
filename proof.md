# How a spherical light sail's escape points distinguish its beams

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

## 1. Results

In the specular sphere model of [PC-91324](https://github.com/OpenRSI-Foundation/physics-commons/issues/12161), let $C_m$ be the leading transverse escape barrier with at most $m$ physical beams at high thrust, and $C_\infty$ the unrestricted value. We prove
$$
       0\le C_\infty-C_m=O(m^{-3/2}\sqrt{\log m}).               \tag{1}
$$
This does not settle whether the gap is eventually zero. We give an equivalent geometric criterion for exact attainment, using the critical points at the escape level.

Use the compact reduction from [our original note, Sections 2–4](https://github.com/DelicateNorman/spherical-sail-barrier/blob/3c9fc8dc2f52b3499641fdaeeb0e3a405383ea17/proof.md). For a unit direction $e$ and offset $s\in[0,\infty]$ put
$$
 f_s(v)=(s+v)_+^{3/2}-s^{3/2}-\tfrac32\sqrt s\,v,\qquad f_\infty=0.
$$
For a measure of mass at most one on this cylinder, set
$$
           J(y)=-\tfrac34 |y|^2+\int f_s(e\cdot y)\,d\nu(e,s).
$$
Let $D(J)$ be the infimum of the path maximum from zero to radius 4. The quoted reduction gives $C_\infty=8\max D(J)$, and $C_m$ uses at most $m-1$ atoms. The extra beam accounts for the center. A maximum exists, is positive and may be studied without imposing a local-minimum constraint. These statements concern the limit at vanishing thrust deficit. We make no error claim for finite power deficits.

[The five-beam result #13702](https://github.com/OpenRSI-Foundation/physics-commons/issues/13702) compares finite designs with radial illumination and bounds the directional moment. We use the compact model of the proposal. Our arguments require none of the numerical bounds in that submission.

\newpage

Write $b=C_\infty/8$, $k=(4b)^{1/4}>0$. Fix any unrestricted maximizer, now writing $\nu$ for the measure in coordinates $(e,T)$ with $T=s/k^2$. Use $y=k^2 X$ and
$$
        W(X)=k^{-3}J(k^2 X)=-\tfrac34 k|X|^2+
                     \int f_T(e\cdot X)\,d\nu .
$$
On the disk $|X|\le R=4/k^2$ the barrier is $k/4$. The same scaling for any other admissible measure gives a barrier at most $k/4$. Call
$$
            Z=\{X: |X|\le R,\ W(X)=k/4,\ \nabla W(X)=0\}
$$
the critical set at the escape level.

**Contact theorem.** There is a probability $\lambda$ on $Z$, called a witness, satisfying
$$
 \int X\,d\lambda=0,\qquad
 \int XX^{\mathsf T}d\lambda=\int ee^{\mathsf T}d\nu,\qquad
 \int (T+e\cdot X)_+^{3/2}d\lambda-T^{3/2}\le k                   \tag{2}
$$
for all unit $e$ and finite $T\ge0$. Equality in the last test holds throughout the support of $\nu$, which has full mass and lies at offsets bounded above and away from zero. For two different points $(e_i,T_i)$ in this support set $U_i=T_i+e_i\cdot X$. For any such witness we have
$$
 \lambda\{U_1 U_2<0\}\ \ge\
 c\left(|e_1-e_2|+|T_1-T_2|\right)^{5/2},                  \tag{3}
$$
with $c>0$ independent of the pair. Also $\lambda\{|U_i|\le h\}\le C\sqrt h$. Thus distinct beams must disagree on illumination somewhere on the witness. A grazing point itself has zero weight for that beam.

\newpage

**Finite attainment.** The following conditions are equivalent, with existence of a suitable maximizer understood in each.

* Some fixed physical beam count attains $C_\infty$.
* The critical set $Z$ is finite.
* There is a finite witness.
* There is a witness with no grazing pair in the two supports, that is, $T+e\cdot X\ne0$ for all $(e,T)\in\operatorname{supp}\nu$ and $X\in\operatorname{supp}\lambda$.

More precisely a witness on $n$ points permits at most $n(n+1)/2$ rim beams. A finite support of $l$ rim beams gives at most $3^l$ critical points. For infinite support, **every accumulation point** of the rim support grazes some point of the support of **every** witness. The distinction between no grazing in the supports and zero measure of grazing is essential here.

## 2. Moving the center and the level set

The kernel satisfies $0\le f_s(v)\le |v|^{3/2}$ by the half-Hölder estimate on the square root of the positive part. In particular $J<0$ outside and on the radius-four circle. All potentials are $C^1$ by the same estimate on derivatives and dominated convergence. We may pad any missing mass at infinite depth for now.

We first show that a free linear term is allowed for a comparison around the optimal measure. Let $\eta$ be any probability on the cylinder. Suppose
$$
 \widetilde W(X)=-\tfrac34 k|X|^2+\ell\cdot X+
                    \int f_T(e\cdot X)\,d\eta
$$
is strictly above $k/4$ on the boundary of a bounded open set containing zero. Minimize $\widetilde W$ on the closure. Its minimum at $X_0$ is nonpositive and interior. Translate by $X_0$ and subtract the minimum. The gradient there is zero, so linear terms cancel in the Taylor remainders.

\newpage

The new offsets are $T'=T+e\cdot X_0$ for finite offsets. A negative $T'$ produces the remainder $(T'+v)_+^{3/2}$, dominated by $f_0(v)$. Thus replacing negative offsets by zero gives a feasible potential dominating the translated difference, just as in the original recentering argument. Its value is strictly above $k/4$ on the translated boundary. Every path to a sufficiently large radius crosses that compact boundary. Since feasible potentials are negative at and beyond radius $R$, extending a path radially proves a strict barrier improvement even to radius $R$, a contradiction.

Let $\Omega$ be the component of $\{W<k/4\}$ containing zero. Its closure is strictly inside the disk since any intersection with its boundary circle would, by strict negativity there and openness, allow an escape below the barrier. Its boundary is compact and lies on the level $W=k/4$.

Consequently no continuous function of the form
$$
 P(X)=\ell\cdot X+\int f_T(e\cdot X)\,d(\eta-\nu)
$$
can be strictly positive on $Z$. To justify testing just critical points, choose a smooth vector field $V$ supported away from zero with
$$
              P+\nabla W\cdot V>0\qquad\text{on }\partial\Omega
$$
if $P$ were strictly positive at the critical points. Indeed a sufficiently large positive multiple of $\nabla W$ works by compactness, then approximate uniformly near the boundary and cut off. For small $\tau>0$ the map $X\mapsto X+\tau V(X)$ is a homeomorphism fixing zero, using a compactly supported field and $\tau\|\nabla V\|_\infty<1$. The first-order expansion of $W+\tau P$ on the moved boundary is uniform and gives a strict improvement of the forbidden kind. This argument with $P=0$ also excludes empty $Z$.

\newpage

## 3. Dual contact equations

Separate the convex family of restrictions of $P$ in Section 2 from the open cone of strictly positive functions in $C(Z)$ by Hahn–Banach. The family contains zero, so the separating functional can be oriented nonpositive on it and nonnegative on the positive cone by scaling. By continuity the functional is positive on nonnegative functions in the weak sense. By the representation theorem for positive functionals, after normalization it is integration against a probability $\lambda$.

Write $\mathbb E$ for integration against $\lambda$. Free choice of $\ell$ gives $\mathbb E X=0$. Define
$$
            S(d,T)=\mathbb E(T+d\cdot X)_+^{3/2}-T^{3/2}
$$
for $d\in\mathbb R^2$, $0\le T<\infty$. For unit $e$, $S(e,T)=\mathbb E f_T(e\cdot X)$ extends continuously to zero at infinity, by Taylor expansion for $T>2R$. Testing single-atom competitors gives
$$
 S(e,T)\le M=\int S(e,T)\,d\nu=\frac{k}{4}+\frac{3k}{4}\mathbb E|X|^2>0 .
$$
Thus equality holds on the entire closed support, excluding infinity and any missing mass. At an equality point with $T=0$, positivity would require $\mathbb E(e\cdot X)_+^{3/2}>0$, so the right derivative in depth would be positive. This is impossible. Compactness now gives
$$
             0<T_{\min}\le T\le T_{\max}<\infty
$$
throughout the support.

At a support point abbreviate $U=T+e\cdot X$, $a=\sqrt{U_+}$ and $A=\sqrt T$. Differentiating at the maximum in depth and angle gives
$$
             \mathbb E a=A,\qquad \mathbb E Xa=M e.
$$
Indeed the vector in the second equation has zero tangential component and radial component $\mathbb E a^3-T\mathbb E a=M$. These first derivatives are valid even for grazing rays by continuous differentiability and compactness.

\newpage

On $Z$ stationarity gives
$$
                kX=\int e(a-A)\,d\nu.                            \tag{4}
$$
Multiply by $X^{\mathsf T}$ on the right and take expectation. This yields
$$
          k\mathbb E XX^{\mathsf T}=M\int ee^{\mathsf T}\,d\nu.
$$
The trace gives $k\mathbb E|X|^2=M$. Substituting back into the expression for $M$ shows $M=k$, proving (2). Homogeneity gives
$$
                    S(d,T)\le k |d|^{3/2}                        \tag{5}
$$
including $d=0$. All subsequent arguments work for any probability on $Z$ satisfying (2). Indeed its second moment has trace one, forcing equality on the beam support by integration, hence the same first derivative identities.

### Grazing

For $0<h<T_{\min}/4$, compare the depth of any support point with the two depths $T\pm2h$. The average of the two contact tests there is at most the test at $T$. With $\Phi(w)=w_+^{3/2}$, this means
$$
 0\le\mathbb E\,[\Phi(U+2h)+\Phi(U-2h)-2\Phi(U)]
       \le (T+2h)^{3/2}+(T-2h)^{3/2}-2T^{3/2}\le C h^2 .
$$
The integrand is nonnegative everywhere by convexity. On $|U|\le h$ it is at least $c h^{3/2}$ by scaling and strict positivity of the unit-scale difference on $[-1,1]$. This proves the stated bound on grazing mass, enlarging $C$ for larger $h$. In particular $\lambda\{U=0\}=0$ for each fixed support point.

\newpage

## 4. The two-beam inequality

In fact (3) holds between any two beams at equality in the last test in (2), even unused ones. The entire equality set is compact in positive finite depth by the same argument as in Section 3. The derivative and grazing arguments apply unchanged, with the depth bounds taken over that set.

Take two such points and write $a=\sqrt{(U_1)_+}$, $b'=\sqrt{(U_2)_+}$, $A=\sqrt{T_1}$, $B=\sqrt{T_2}$. In this section use $z$ as the second argument of the following remainder, to keep $b$ for the original barrier.
$$
 L(a,z)=\left(\frac{a^2+z^2}{2}\right)^{3/2}
          -\frac{a^3+z^3}{2}+\frac{3}{16}(a-z)(a^2-z^2)
            \qquad(a,z\ge0).
$$
The coefficient $3/16$ is fixed by cancellation of the quadratic term about the diagonal.

### Convexity with a quantitative remainder

In variables $u=(a+z)/2$, $v=(a-z)/2$ this is
$$
             L=(u^2+v^2)^{3/2}-u^3-\tfrac32 u v^2.
$$
Set $r=\sqrt{u^2+v^2}$, $q=u/r$, $j=v/r$ when $r>0$. The Hessian in $(u,v)$ divided by $3r$ is
$$
    \begin{pmatrix}(1-q)^2 & j(q-1)\\ j(q-1)&2-q-q^2\end{pmatrix}.
$$
Its trace is $3(1-q)$ and determinant $(1-q)^3$. Its smaller eigenvalue is at least $(1-q)^2/3$, by the determinant divided by the trace when $q<1$ and directly at $q=1$. Consequently on any fixed bounded part of $u\ge|v|$ the full Hessian dominates $c\,v^4 I$. Indeed
$$
          r(1-q)^2=\frac{v^4}{r^3(1+q)^2},
$$
and the Hessian extends continuously to zero.

\newpage

For a segment from $(A,B)$ to $(a,z)$ in a bounded nonnegative square, Taylor's integral formula now gives
$$
 L(a,z)-L(A,B)-\nabla L(A,B)\cdot(a-A,z-B)
   \ge c |A-B|^4\big((a-A)^2+(z-B)^2\big).
$$
Here the linear change of variables divides squared lengths by two, and, with $v_0=(A-B)/2$,
$$
 \int_0^1(1-t)|v_0+t(v-v_0)|^4\,dt\ge c|v_0|^4.
$$
For $v_0\ne0$ divide by $|v_0|^4$. With slope $s=(v-v_0)/v_0$ the normalized integral is at least $1/18$ by Cauchy–Schwarz, since
$$
 \int_0^1(1-t)(1+st)^2\,dt=\frac{(s+2)^2}{12}+\frac16 .
$$
For $v_0=0$ the claim is immediate.

Use this estimate at $(a,b')$ and take expectation. The linear term vanishes by the contact equations. Both variables and their means are bounded by $Q=\sqrt{T_{\max}+R}$. Furthermore
$$
 k=\mathbb E a^3-A^3=\mathbb E[(a-A)^2(a+2A)]
       \le 3Q\mathbb E(a-A)^2.
$$
Hence the Jensen gap satisfies
$$
        \mathbb E L(a,b')-L(A,B)\ge c |T_1-T_2|^4 .              \tag{6}
$$

### Averaging the two contacts

Let $\Delta=|e_1-e_2|+|T_1-T_2|$. With $\Phi(w)=w_+^{3/2}$ as before,
$$
\begin{aligned}
 \Phi((U_1+U_2)/2)\ \ge\ &
       (a^3+(b')^3)/2-\tfrac3{16}(a-b')(U_1-U_2)\\
       &+L(a,b')-C\Delta^{3/2}\mathbf 1_{\{U_1 U_2<0\}}.
\end{aligned}
$$
For common weak sign this is an identity, including the case of two nonpositive arguments. For strict opposite signs all terms before the error are bounded in modulus by a constant times $\Delta^{3/2}$ since $|U_i|\le |U_1-U_2|\le (1+R)\Delta$.

\newpage

Take expectations and subtract the corresponding exact identity at $(T_1,T_2)$, using
$$
 \mathbb E[(a-b')(U_1-U_2)]
      =(A-B)(T_1-T_2)+k|e_1-e_2|^2.
$$
With $d=|e_1-e_2|$ and bars denoting arithmetic means, (6) gives
$$
 S(\bar e,\bar T)\ge k-\tfrac{3k}{16}d^2
       +c|T_1-T_2|^4-C\Delta^{3/2}\lambda\{U_1U_2<0\}.
$$
But by (5) and the second derivative bound for $(1-x)^{3/4}$ on $[0,1)$,
$$
 S(\bar e,\bar T)\le k(1-d^2/4)^{3/4}
         \le k-\tfrac{3k}{16}d^2-\tfrac{3k}{512}d^4 ,
$$
including $d=2$ by continuity. The quadratic terms agree. Comparing the remaining terms and using $d^4+|T_1-T_2|^4\ge\Delta^4/8$ proves (3).

### Why the strict sign change matters

If a sequence of distinct support points tends to a support point $(e,T)$, (3) supplies for each term a witness support point with strictly different signs for that term and the limit. Along a convergent subsequence of those witness points we obtain $T+e\cdot X=0$. This implication concerns topological supports, even though every individual grazing line has measure zero.

The argument uses both beam parameters. Applying the angular inequality alone would leave open the possibility of arbitrarily many distinct depths for one direction in a region of constant signs. The Jensen gap in (6) rules that out.

\newpage

## 5. Finite attainment

Suppose first that $\nu$ consists of $l$ atoms of weights $p_i$. Every critical point, at any level, satisfies (4). Choose the set $I$ of positive $U_i$ and set the other $a_i$ to zero. Substituting
$$
 X=\frac1k\sum_i p_i e_i(a_i-A_i)
$$
in $a_i^2=T_i+e_i\cdot X$ for $i\in I$ gives $|I|$ equations with left sides $a_i^2$ and affine right sides. On the common solutions every polynomial in the variables $a_i$ is a linear combination of square-free monomials by reducing total degree. On any finite subset of distinct solutions, polynomials interpolate all values, for instance by taking products of separating linear factors with constant terms. Therefore there are at most $2^{|I|}$ solutions, including the case of empty $I$. Each determines $X$. Summing over subsets bounds the entire critical set by $3^l$.

Conversely, suppose a witness has support $X_1,\ldots,X_n$. Every beam in the support has strict signs there, by the grazing estimate and positive point masses. Section 4 says the sign patterns are all different. In the plane of $w=e/T$, the lines
$$
                        1+w\cdot X_j=0
$$
cut out at most $1+n(n+1)/2$ open regions, since the $j$th line adds at most $j$ regions. The all-positive region contains zero and is unavailable. Indeed if all $U$ were positive, $\mathbb E\sqrt U=\sqrt T=\sqrt{\mathbb E U}$ would force a constant $U$ by strict concavity, contradicting $S(e,T)=k>0$. Thus there are at most $n(n+1)/2$ rim beams. This count even includes all the unused beams passing the contact test at equality.

The compact reduction gives an optimizer in the finite class whenever its value matches the unrestricted optimum. Such an optimizer has finite $Z$, hence a finite witness, hence no grazing pair in the two supports. Conversely the absence of such pairs precludes infinite rim support by compactness and the accumulation result in Section 4. This proves all the equivalences.

\newpage

### A check on the scope of the test

It is important to test *unused* beams in (2). An example with two perpendicular rim beams illustrates this point. Here use a trial scale $\kappa=128^{-1/4}$ in place of $k$. Give the two coordinate directions weight $1/2$ each and set $A=\sqrt T=1/(8\kappa)$. The scaled potential is $w(X_1)+w(X_2)$ with
$$
            w(t)=-\tfrac34\kappa t^2+\tfrac12 f_T(t).
$$
The origin is a strict minimum locally. The two adjacent maxima of $w$ are at
$$
             t_-=-1/\sqrt2,\qquad t_+=\sqrt2,\qquad
             w(t_-)=w(t_+)=\kappa/4 .
$$
Indeed $w'(t)=\tfrac34(\sqrt{(T+t)_+}-A-2\kappa t)$, with zeros $t_-,0,t_+$, negative at large positive $t$ and positive at large negative $t$. The square $[t_-,t_+]^2$ has boundary at least $\kappa/4$, and a coordinate ray escapes at that value.

On each axis put mass $1/3$ at $t_-$ and $1/6$ at $t_+$. These four points have mean zero, second moment matrix $I/2$ and the critical level required. For either beam $a=0,3A,A$ at the negative, positive and off-axis points respectively. This gives
$$
            \mathbb E a=A,\qquad \mathbb E Xa=\kappa e,
           \qquad S(e,T)=\kappa .
$$
But for $d=(1,1)/\sqrt2$ one has $S(d,0)=1/3>\kappa$. Thus the displayed contact identities alone would miss a violation of the comparison with other beams. This example has exactly the three-physical-beam value $8\kappa^4/4=1/64$ of the original note.

\newpage

## 6. Quantitative finite approximation

We finish with (1). The proof only needs the compact depth interval found in Section 3. Write the angular and depth parameters as a unit square by linear rescaling, choosing a nondegenerate closed interval of strictly positive depths containing the support. Use either representative at the angular seam. For $|X|\le R$ write the kernel as
$$
        K_X(\theta,T)= f_T(e_\theta\cdot X),\qquad
        G_X(\theta,T)=T+e_\theta\cdot X .
$$
Here $(\theta,T)$ denote the original coordinates, with cell sizes measured on the rescaled square. All Lipschitz constants needed below are uniform for $X$ in the disk. We may first approximate $\nu$ by a finite probability to uniform kernel error at most $N^{-2}$, by moving masses of sufficiently small cells to representatives. This auxiliary probability may have an arbitrarily large number of atoms.

### A partition with a mass bound

Take integer $N\ge2$ and $j_0=\lfloor(\log_2 N)/2\rfloor$. At level $j$ with side $h=2^{-j}$ split a dyadic square into four if its mass exceeds
$$
              M_j=\frac{N^{-3/2}}{h(1+|j-j_0|)^2}.
$$
Assign boundary points consistently to one child. The process terminates since $M_j$ tends to infinity. The total number of splits is at most
$$
       \sum_{j\ge0}\min\{4^j,N^{3/2}2^{-j}(1+|j-j_0|)^2\}=O(N),
$$
using the first bound through $j_0$ and the second thereafter. There are $O(N)$ leaves.

In each nonempty leaf independently, choose a random replacement of its mass on at most six original points, preserving the six moments of total degree at most two in the two parameters, including mass. The replacement can have expectation exactly the original measure in that leaf. Indeed the nonnegative weights satisfying the moment equations on its finite support form a bounded polytope containing the original weights. Each vertex has at most six positive weights by linear dependence of any seven columns. Sample vertices according to a convex decomposition of the original weights.

\newpage

### A square-sum bound at fixed displacement

Classify level-$j$ cells by the center values $mh\le |G_X|<(m+1)h$ for integers $m\ge0$. Each class contains at most $C/h$ cells. For each angular column the center values of $G_X$ are equally spaced with step a fixed positive multiple of $h$, and the two intervals have length $h$ each.

On each such cell there is a polynomial of degree at most two with uniform error for $K_X$ at most
$$
                          C h^{3/2}(1+m)^{-3/2}.                 \tag{7}
$$
The smooth subtractions in $f_T$ have Taylor error $O(h^3)$, admissible since $mh$ is bounded. For bounded $m$, approximate $\Phi(G_X)$ by zero using the Lipschitz bound on $G_X$. Once $m$ exceeds a fixed threshold, the cell stays at distance at least $mh/2$ in argument from grazing. Then all third partial derivatives of $\Phi(G_X)$ are bounded by $C(mh)^{-3/2}$ by the chain rule, giving (7) by Taylor approximation.

The signed errors from the leaves are independent and centered. By moment preservation the absolute error from each leaf is bounded by twice its mass times (7). Thus the sum of the squares of these bounds is at most
$$
 C\sum_j M_j^2 h^3 h^{-1}\sum_{m\ge0}(1+m)^{-3}
              \le C' N^{-3}.
$$
The centered sum has tail at most $2\exp(-c N^3 t^2)$ for deviations exceeding $t>0$. Indeed for each mean-zero summand bounded in magnitude by $a$ its exponential moment at $s$ is at most $\cosh(sa)\le\exp(s^2a^2/2)$ by convexity, and one uses independence and optimizes the exponential Markov bound for both signs.

\newpage

### Uniformity over all paths

Take an $N^{-2}$-net of the disk of size $O(N^4)$. By the union bound some outcome has error at most $C N^{-3/2}\sqrt{\log N}$ on the net for a sufficiently large constant. Both potentials have uniformly bounded Lipschitz constants in $X$, so extending to the entire disk and including the initial discretization adds only $O(N^{-2})$.

Taking a path maximum and then an infimum changes the answer by at most the uniform error. Scaling back multiplies it by the fixed factor $8k^3$. The replacement uses at most $C_0 N$ rim atoms with a fixed $C_0$. Choosing $N=\lfloor(m-1)/C_0\rfloor$ for large $m$ leaves room for the physical center beam and proves (1).

## 7. Scope and checks

The contact test uses stationarity at a positive escape level and variation of an enclosing boundary. It does not require an optimal path, differentiability of the barrier as a function of the measure, an isolated saddle, or a nonsingular Hessian at any escape point. The only differentiability used for the deformation is $C^1$ of the potential in displacement.

The files accompanying this note check the identities, the boundaries of the sign cases, the example in Section 5 and the moment-preserving approximation on finite inputs. The proofs are analytic. These checks can detect errors in formulas and implementations but cannot establish the universal bounds by sampling.

The remaining question is whether there is an optimizer admitting the finite configuration of Section 5, or whether every optimizer must have accumulation and grazing. The rate in (1) permits either possibility.
