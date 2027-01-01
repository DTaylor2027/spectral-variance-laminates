# Spectral variance in three-dimensional hierarchical laminates

**Dylan Taylor**

Independent Researcher · Denver, Colorado, USA · ORCID [0009-0002-2407-2482](https://orcid.org/0009-0002-2407-2482)

*Version 4.1 · 1 January 2027 · Preprint*

### Abstract

We study the variance of the normalized trace spectral measure of a three-dimensional two-phase hierarchical laminate at prescribed mean. An earlier stopping rule for a matrix comparison gives a uniform lower bound of 0.330320853055 for the normalized variance ratio and a limiting bound of 0.347004654672 as the scaled mean shift tends to zero. Two exact calculations certify the scalar inequalities.

We characterize reachable matrix states, determine sharp visit probabilities under monotonicity and construct first hits where every commuting continuation trial is strictly suboptimal. We construct first-hit laws with an arbitrarily large shared index at fixed moments. Assuming the planar results of [6], their wire representation cost is unbounded.

### Principal bounds

Let $f$ be the selected volume fraction, $g=1-f$ and $\delta$ the spectral mean minus $g/3$. For variance $V$ put $X=g\delta$, $Y=g(V+\delta^2)$ and $R=Y/X^{3/2}$ for $X>0$. The table gives lower bounds on $R$. In the model the corresponding ratio is $B/A^{3/2}$ for $A>0$.

| Scope | Version 3 | Theorem 12 | Theorem 13 |
| --- | ---: | ---: | ---: |
| Physical, all shifts | 0.329341424489… | 0.329391848547… | 0.330320853055… |
| Model and small shifts | 0.343834191074… | 0.343970935529… | 0.347004654672… |

The first row requires no isotropy. The second holds uniformly for the finite model and in the small-shift limit for physical laminates. Theorem 13 also gives the finite-shift correction. The sharp infimum remains open.

**Reading guide.** The Version 3 column gives the baseline in Theorems 3 and 4. Sections 11–14 treat reachability and §§15–19 develop the continuation argument. Theorems 13–15 give the improved bounds, noncommuting examples and tensor result.

## 1. The moment problem

### Spectral normalization

Assume $0<f<1$ throughout. Give the phases conductivities $1+h$ and $1$ with $h>-1$. Write $\chi$ for the indicator of the first phase and $K(h)$ for the effective tensor. The normalized trace measure $\nu$ on $[0,1]$ has total mass one and satisfies [1, 2]

$$
\frac{\operatorname{tr}K(h)}{3}=1+fh-\frac{fg h^2}{3}\int_{[0,1]}\frac{d\nu(t)}{1+ht}.
$$

With $q$ its mean, $\delta=q-g/3$. The lower inequality $Y\ge cX^{3/2}$ reads $V\ge c\sqrt{g}\,\delta^{3/2}-\delta^2$. The question concerns the first two moments within a class of laminates. It is distinct from approximating an entire response function as in Milton's Problem 4 [3].

### Constructions and baseline bounds

**Theorem 1 (conditional on [4, §4], tables rerun in B.2).** For every $0<f<1$ and $0<\delta\le g/12$, there exists a finite hierarchical laminate isotropic at every contrast satisfying

$$
0.3848490693458982<R<0.3848490693458983<2/(3\sqrt{3}).
$$

**Theorem 2 (conditional on [4, §5], checks rerun in B.2).** On the same interval, strict improvement on $2/(3\sqrt{3})$ is possible with all normals within any prescribed positive angle of signed coordinate directions of a single frame. No conclusion at zero tolerance follows.

For the two baseline results write $c(C)=2/\sqrt{27C}$.

**Theorem 3 (baseline).** Every finite physical tree satisfies $Y\ge c_G X^{3/2}$, where $c_G=c(1.3658515755)$. The inequality passes to limits of moment pairs.

**Theorem 4 (baseline model and transfer).** Put $c_S=c(1.2531357075)$. In the model of §2, $B\ge c_S A^{3/2}$. For unrestricted physical trees with $X>0$,

$$
R\ge c_S[1-g_0(u)]^{3/2},\qquad u=\min(1/6,11Y/(3X)),
$$

$$
g_0(u)=\sqrt{2u-3u^2}-u.
$$

In particular $\liminf R\ge c_S$ as $X$ decreases to zero. When the additional column condition of §3 holds on every selected edge, $R\ge c_S$ at every positive shift.

**Guide.** Theorem 13 in §20 strengthens Theorems 3, 4 and 12. Symbols $c_G,c_S,C_G,C_S$ in §§1–14 refer to the baseline. Appendix A pins the certificates and counts.

## 2. From the conductivity tree to matrix states

### The finite model

Matrix states are real symmetric of size three. Write $N=nn^\top$ for a unit normal, $|H|$ for the Frobenius norm and $E_c$ for expectation over the children of a node. The root has scalar $P$. Each node has $\operatorname{tr}H=0$ and budget $Q=P+H\succeq0$. The rules on a binary or unary step are

$$
P'=P+\xi N,\qquad d=-E_c\xi\ge0,\qquad E_cH'=H,
$$

$$
(H'-H)n=0,\qquad C=d|Hn|^2.
$$

All retained child probabilities are positive. At selected leaves $P_T=-H_T$. Define $A=E|H_T|^2$ and $B=E\sum C$. Scaling both matrices by a positive factor scales $A$ quadratically and $B$ cubically. A **coat** decreases $P$ by $dN$ with $H$ fixed. A **fixed-P split** preserves $P$, averages the child fields to $H$ and fixes the normal column. These two operations define the elementary class.

### Physical representation

Use volume-weighted means on leaves. Each split supplies a normalized mean-zero Haar function supported at its node and constant on each child. Let $\Gamma$ project each column of the coefficient at that split onto the split normal. These functions form an orthonormal basis off the constants. The tangential field and normal flux conditions for the three loadings imply $\mathcal E=I-h\Gamma(\chi\mathcal E)$.

Set $v=\chi I$, $\mathcal T=\chi\Gamma\chi$, $W=\Gamma v$ and $M=\chi(W-gI/3)$. The operator $\mathcal T$ is a positive contraction and $\chi\mathcal E=(I+h\mathcal T)^{-1}v$. Taking traces of the Haar coefficients gives $\operatorname{tr}W=\chi-f$ and $|W|^2=fg$ in the volume norm. If $\omega$ is the spectral measure at $v$ divided by $f$, its mass is three and its first moment is $g$. Separating the constant term of the resolvent gives $d\nu=t\,d\omega/g$. Hence

$$
X=|M|^2/f,\qquad Y=|\Gamma M|^2/f.
$$

Indeed $M=(\mathcal T-gI/3)v$ and insertion of $\mathcal T$ in its squared norm gives the second expression. This also proves $X\ge0$ and $Y=0$ if $X=0$.

## 3. Physical splits and realization

At scale $\ell>0$, let $p$ be the local fraction of phase one and let a bar denote the average in the current node. Set

$$
P=(gI/3-\bar W)/\ell,\qquad J=\bar M/\ell,\qquad H=J/p\quad(p>0).
$$

At $p=0$ both $J$ and the selected mass vanish. Interpret $pQ$ as $pP+J=0$ there, without defining $H$. At a split with raw shares $s_i$, the selected shares are $s_i p_i/p$. Thus $H$ is a martingale. Its trace vanishes by the formula for $\operatorname{tr}W$. At the root $P_0=gI/(3\ell)$ and at every selected node $\operatorname{tr}P=(1-p)/\ell$. Selected leaves satisfy $H_T=-P_T$.

### Two identities

The Haar contribution to $\bar W_i-\bar W$ is $(p_i-p)N$. With $\Gamma_*$ restricted to splits in the current subtree, the projection identity gives $\ell p\,v^\top Qv=E_{\rm raw}|\Gamma_*(\chi v)|^2$ for every constant vector $v$. In particular $Q\succeq0$. Averaging over the children and taking the variance of the normal column of $J$ gives

$$
P_i=P+(p-p_i)N/\ell,\qquad pQ=\sum_i s_i p_i Q_i+\operatorname{Var}_{s}(p_i)N/\ell,
$$

$$
C=\frac{\sum_i s_i|J_i n|^2-|Jn|^2}{p\ell},\qquad A=X/\ell^2,\qquad B=Y/\ell^3.
$$

The cost formula follows by summing the orthogonal Haar energies of $\Gamma M$ with selected path weights. If $(H_i-H)n=0$ on the selected edges then $C=d|Hn|^2$, with $d=\operatorname{Var}_{s}(p_i)/(p\ell)$. Physical edges need not satisfy this extra condition.

### Realizing the elementary rules

A coat of size $d$ raises the continuing fraction to $p+\ell d$. Give this child raw share $p/(p+\ell d)$ and its pure phase-two sibling the rest. The selected path continues with probability one. At fixed $P$, use the prescribed shares as raw shares with both fractions equal to $p$. Whenever the budget is zero, the continuing fraction is one. Conversely, positive fractions, these recursions, terminal equality and conditional averaging identify the physical fields. The recursion for $P$ holds forward, and $H$ is recovered uniquely by averaging from the selected leaves.

## 4. Upper constructions and the interval of shifts

The construction results are carried forward from [4, §§2–5]. We describe the mechanism and specify which earlier data they use. The proof of the new lower estimates is independent of those data.

### Staircase and planar completion

From $P=2I$, $H=0$, keep a diagonal matrix $a$ with nonnegative entries and a distinguished coordinate $i$. Put $S=\operatorname{tr}a$, $P=2(I-a)$ and $H=a-S e_i e_i^\top$. Here $n$ is an even integer at least four. Increase $a_j$ for $j\ne i$ by $h=1/n$ using a coat of size $2h$. Take the unaffected third axis as normal and assign the new distinction to $i$ or $j$ with probabilities $S/(S+h)$ and $h/(S+h)$. The average field is unchanged.

At round boundaries the entries are a permutation of $(m,t,t)$ with $m\ge t$. If the unique largest entry is distinguished, raise both smaller entries in succession. Otherwise raise a largest nondistinguished entry. Pair sums stay at most one, keeping the budget nonnegative. Exit at $m+t=1$. For $t=j/n$, $j\ge1$, the masses of a distinguished unique maximum and of all other exits are respectively

$$
\frac{3j}{(n+j-1)(n+j)}\quad(2j<n),\qquad
$$

$$
\frac{3(n-j)}{(n+j)(n+j-2)}\quad(2j\le n).
$$

These follow by induction on the round number [4]. The cost accumulated on the way to that exit is the sum of $v(v-1)(2v-1)/(3n^3)$ over the three entries of $(n-j,j,j)$.

To end a branch, choose $u\ne0$ and remove $(Qu)(Qu)^\top/(u^\top Qu)$ from $Q$ by a coat, skipping this operation when $Qu=0$. Let $x,y$ be the remaining plane eigenvalues, $\lambda=1+u^\top Hu/|u|^2\ge0$, $a_1=\min(x,\lambda)$, $a_2=\min(y,\lambda)$ and $r=(a_1+a_2-\lambda)_+$. Truncate by coats and split in the plane to the two permutations of $(a_1+a_2-r,r)$ with the required weights. In $M$ equal decrements of $r$, coat the larger entry and average the two reordered targets. A final rank-one coat exhausts the budget.

Write $D=[\lambda^3-(\lambda-x)_+^3-(\lambda-y)_+^3+(\lambda-x-y)_+^3]/3$. Summing the plane permutation variances gives the following conditional moments, using the incoming $Q,H$.

$$
A_c=|H|^2+2a_1a_2-r^2(1+1/M),
$$

$$
B_c-A_c=\operatorname{tr}[(Q-I)H^2]-D+r^3/(3M^2).
$$

A centered plane increment squares to a scalar times the plane projector. Its change in the trace term matches the change in $D$ after averaging. A coat cancels the drop in the trace term against its cost, while each small coat decreases $D$ by $(r/M)^3/3$. This accounts for the finite remainder.

### The oblique branches

The ordinary completion gives limiting moments $A=3$, $B=2$. Theorem 1 instead uses $n=10000$, $M=20000$ and two successive oblique splits at the smaller-coordinate exits $1\le j\le4899$. In a plane perpendicular to the proposed normal, take a supported trace-free matrix $L$. Children $H+(1-p)L$ and $H-pL$ with probabilities $p,1-p$ preserve the mean. The grandchildren then choose their own clearing directions. The rational parameters, positive-budget checks and square-root enclosures are those of [4, §4, two-stage construction]. The rerun in Appendix B recovers the enclosures of [4, §4]

| Moment | Lower integer | Upper integer |
| --- | ---: | ---: |
| $10^{32}A$ | 300697515814690524910451772936271 | 300697515814690524910451772946274 |
| $10^{32}B$ | 200671270828257148674892970854720 | 200671270828257148674892970864721 |

Denote the row endpoints by $a_-,a_+$ and $b_-,b_+$. Comparing $10^{32}b_-^2/a_+^3$ and $10^{32}b_+^2/a_-^3$ with the squared endpoints in Theorem 1 proves both strict inequalities. Rounding the moments first would lose the last digit of the lower comparison.

For Theorem 2 the single oblique perturbation in [4, §5] has slope $z$, is applied on $1/5\le t\le23/100$ and has mean cubic gain in $B-A$ with coefficient $(6500t^3+5600t^2-2245t+99)/(11250(1+t))<-0.003$. The same construction has $A=3+c z^2+O(z^3)$ with $c>0$. Take both mesh denominators equal to the least even integer at least $z^{-3}$. The error in $B-A$ from the staircase and completion is of order $z^6$ by [4, §5]. All normals approach signed axes.

For either construction choose $\ell=\sqrt{g\delta/A}<g/6$. Three zero-cost outer coats bring $P_0$ to $2I$. Continuing fractions stay positive. The signed-permutation averaging of [4, §4] first diagonalizes the response and then equalizes its entries at every contrast. The added splits preserve both moments because the initial fields are zero and the initial $P$ is scalar.

## 5. Matrix potential and split inequality

From now on $h>0$ is a profile parameter. For $b,\gamma>0$ and real $K$, apply spectral calculus to

$$
\phi(z)=-Kz^2+bz^3/3+2\gamma[\log(1+z/h)-z/h].
$$

$$
\Psi_Z=\operatorname{tr}[P(ZH+HZ-Z^2)+\phi(Z)+\phi'(Z)(H-Z)],
$$

$$
\Psi(P,H)=\max_{Z\succeq0,\ Z\succeq H}\Psi_Z(P,H).
$$

The profiles below replace those of [4]. All finite decimals defining parameters are exact.

| Profile | h | K | b | γ |
| --- | ---: | ---: | ---: | ---: |
| S | 1.58251603668 | −2.224209066415 | 0.33333333334 | 13.798751779947 |
| G | 0.821152354765 | −0.964270641289 | 0.33333333334 | 3.399134781380 |

### Maximizers

We recall the argument of [4, §§6–7] to specify the assumptions in the change of profile. The leading term in the test is $-(2b/3)\operatorname{tr}Z^3$, so a maximizer exists and is locally bounded. Adding a small positive scalar matrix restores feasibility under small changes of $H$. This gives continuity of the value.

Set $T=Z-H$, $U=(hI+Z)^{-1}$, $S=P-KI+bZ$ and $\mathcal A(E)=SE+ES-2\gamma UEU$. The gradient in $Z$ is $-M$, with $M=\mathcal A(T)\succeq0$ at a maximum by positive perturbations. Compress to the kernel of $T$ with projection $\Pi$. Since $\Pi M\Pi=-2\gamma\Pi UTU\Pi$, one obtains $TU\Pi=M\Pi=TS\Pi=0$.

In fact $\mathcal A$ is nonnegative on symmetric matrices. Otherwise a lowest eigenmatrix $E$ of negative eigenvalue may be chosen positive semidefinite. Replacing its eigenvalues by absolute values fixes $\operatorname{tr}(SE^2)$ and cannot decrease $\operatorname{tr}(UEUE)$. Self-adjointness and positivity of $M,T$ give $\operatorname{tr}(ET)=0$. Thus $E$ is supported in the kernel. Along $Z+sE$ the first derivative is zero and the second is $-\operatorname{tr}[E\mathcal A(E)]>0$, since $TE=TUE=0$. This contradicts maximality.

### Uniqueness

For any other feasible $Z+F$, the first variation is nonpositive. The polynomial remainder is

$$
-\operatorname{tr}(SF^2)-b\operatorname{tr}(TF^2)-(2b/3)\operatorname{tr}F^3.
$$

Since $T+F\succeq0$, this is at most $-\operatorname{tr}(SF^2)-(b/3)\operatorname{tr}(TF^2)$. Put $Y_0=U^{1/2}FU^{1/2}$ and $D_0=U^{1/2}TU^{1/2}$. The log remainder divided by $2\gamma$ is

$$
\operatorname{tr}[\log(I+Y_0)-Y_0(I+Y_0)^{-1}-D_0Y_0^2(I+Y_0)^{-1}].
$$

In a basis of $Y_0$, the corresponding diagonal of $D_0$ is at least $\max(0,-y)$ for eigenvalue $y>-1$. Substitution bounds each summand by $y^2/2$, strictly for $y\ne0$, by differentiation. Thus for $F\ne0$ the combined remainder is strictly below $-\operatorname{tr}[F\mathcal A(F)]/2\le0$. This also proves sufficiency whenever the first variation is nonpositive and the operator is nonnegative. Uniqueness and local boundedness give a continuous maximizer.

### Splitting with the moving constraint

**Lemma.** In both models, $\Psi(P,H)\le C+E_c\Psi(P',H')$.

In the model, first carry out the mean drift. The derivative of $\Psi_Z(P-sN,H)+s|Hn|^2$ is $|(H-Z)n|^2$. On the remaining centered chord the fixed test is affine, since the field increment kills $n$. In a physical chord $P+pN/\ell$ stays fixed. For fixed $Z$ the function $|Jn|^2+\ell p\Psi_Z$ equals $|(J-pZ)n|^2$ plus an affine term. At a zero-mass endpoint $J=0$, and $H$ is constant along the chord toward it.

At an interior point take one direction at a time and let $D=\Pi\dot H\Pi$, $E=D_+$, $D=E-D_-$. The perturbation $Z+sE+cs^2\Pi$ is feasible for small positive $s$ and large local $c$. The kernel block of the new deficit has first term $sD_-$, its cross block is $O(s)$, and the complementary block is positive definite. The Schur complement gives the claim, with the full-kernel case immediate.

## 6. Stopping the comparison

The change from restoring feasibility in §5 has zero linear term because $M\Pi=0$. Its quadratic coefficient, before multiplication by $\ell p$ in the physical case, is

$$
\operatorname{tr}[E\mathcal A(D)]-\operatorname{tr}[E\mathcal A(E)]/2
$$

$$
=\operatorname{tr}[E\mathcal A(E)]/2+2\gamma\operatorname{tr}(EUD_-U)\ge0.
$$

Indeed the differentiated terms involving $\dot P$ vanish against $E$, and $U,S$ preserve the kernel. The cross term with the negative part is nonnegative since $U D_- U$ and $E$ are positive semidefinite. Repeating for the reverse direction bounds the centered second difference of the optimized chord function below by $-o(s^2)$. This implies convexity. Otherwise subtract an endpoint chord and add a small positive multiple of the quadratic vanishing at the endpoints. A positive interior maximum contradicts this second-difference estimate. For a physical chord the convex function is $|Jn|^2+\ell p\Psi$. Taking the raw average at its endpoints, subtracting $|Jn|^2$ at the parent and dividing by $\ell p$ gives the lemma.

### Two stopping surfaces

Prepare the root with $H=0$ by averaging orthogonal copies if needed. Exchange positive and negative diagonal entries so one mean entry vanishes, then exchange and average the remaining opposite pair. Each step keeps one column fixed. This preparation uses model steps before any physical copies. At zero field, prepend cost-free coats from a scalar $rI$ with $r$ at least the old scalar and $\pi(0)$, where

$$
\pi(z)=-\phi''(z)/2=K-bz+\gamma/(h+z)^2.
$$

The root maximizer is zero by the derivative $-2z(r-\pi(z))$. With $z_1\ge z_2\ge z_3$ the eigenvalues of the optimizer, the stopping functions are

$$
S:\quad z_2+z_3-1,\qquad G:\quad\min_E\operatorname{tr}[(2Z-I)E^2],
$$

where the minimum is over trace-free symmetric $E$ of unit norm. Test each drift and centered chord separately. On a selected edge from a negative value to a nonnegative one, mark its first zero by continuity. A remaining selected leaf is a miss. For two negative endpoints use the whole edge even if its interior touches the surface. The inequality needs only the sign at unmarked nodes. This rule checks endpoints. In §§13 and 21 we also check every point of the designated paths for prior contact.

For completeness, a cut at fraction $\theta_i$ on the segment toward child $i$ uses intermediate shares $\beta_i=(s_i/\theta_i)/\sum_j(s_j/\theta_j)$. From intermediate node $i$ choose child $j$ with probability $\theta_i 1_{i=j}+(1-\theta_i)s_j$. Take $\theta_i=1$ on uncut edges. The marginal returns the original shares. In the physical case use raw shares, interpolate $p,J,P$ and condition afterward. At intermediate fraction $p_i^c$ the selected share is $\beta_i p_i^c/p$. Leave any zero-fraction endpoint uncut. Its selected mass is zero and its raw contribution to the convex function is zero. The budget identity in §3 preserves positivity. Total variance preserves the cost. A model drift can be cut by length since its endpoint budget $Q-dN$ is the child average. The remaining centered chord has zero model cost.

### A frozen test

Freeze $Z$ below a hit. Completing a square in the step cost gives

$$
C\ge 2\operatorname{tr}[Z(PH-E_c P'H')]-\operatorname{tr}[Z^2(Q-E_c Q')].
$$

The residual is $d|(H-Z)n|^2$ in the model and $E_{\rm raw}|(J'-J)n-(p'-p)Zn|^2/(p\ell)$ in the physical tree. Sum over the remaining subtree, use $P_T=-H_T$ and apply martingale orthogonality. Combining the result with the prefix split lemma gives

$$
B-A\ge -C_*+E\sum_{\rm after\ stop}\operatorname{tr}[(2Z-I)(H'-H)^2],
$$

provided $|H|^2+\Psi_Z(-H,H)\le C_*$ at every hit and miss. At a miss use the leaf optimizer. Write $d_i=(Z-H)_{ii}$ in a basis of $Z$. These entries are nonnegative and sum to $\sum_i z_i$. Define $F(z)=z^3-z^2-\phi(z)$. The diagonal part of the required comparison is

$$
J(z,d)=\sum_i[-F(z_i)+F'(z_i)d_i+(1-2z_i)d_i^2].
$$

The remaining terms are $2(1-z_i-z_j)|T_{ij}|^2$ summed over pairs. At hits all pair sums are at least one, by the S rule or by testing G on off-diagonal entries. At misses uniqueness with $P=-H$ gives simultaneous diagonalization. Therefore it suffices to prove $J\le C_*$.

### Reducing the simplex to its edges

For S use $z=(x,t,r)$ with $x\ge\max(t,r)$ and $t+r\le1$. At fixed $d_1$ the score is convex in $d_2$ because its quadratic coefficient is $2(1-t-r)$. Interchanging $t,r$ permits the single edge $d=(u,1-u,0)\sum z_i$.

For G write $(p,q,w)=2z-(1,1,1)$ in decreasing order. There is a diagonal trace-free direction with nonpositive value in the stopping form. If two signed entries sum to a nonpositive number, take their coordinate difference. Otherwise the off-diagonal part is positive definite and the diagonal restriction must supply the direction. Along that direction the score is convex, so it suffices to check all three edges. If $q>0$, the determinant of the diagonal restriction gives $pq+w(p+q)\le0$.

## 7. Rational certificates on the full domains

The log is replaced only in $-F$, with its positive coefficient $2\gamma$. Keep $F'(z)=(3-b)z^2+2(K-1)z+2\gamma z/[h(h+z)]$ exact. Set $c=1/2$ for S and $5/6$ for G, $x=(z/h-c)/(1+c)$ and $r=c/(2+c)$. Define

$$
Q_6(x)=\sum_{j=0}^{6}\binom{6}{j}\binom{13-j}{6}x^j.
$$

Let $N_7$ be the terms through degree seven of $Q_6(x)\sum_{j=1}^7(-1)^{j-1}x^j/j$. Direct coefficient arithmetic gives positive coefficients of $Q_6(y-1)$ and

$$
(1+x)(N_7'Q_6-N_7 Q_6')-Q_6^2=kx^{13},\qquad k>0.
$$

Thus $N_7/Q_6-\log(1+x)$ has minimum zero at zero. Bounding the series tail of $\log(1+c)$ gives

$$
\log(1+z/h)\le 2\sum_{j=0}^{19}\frac{r^{2j+1}}{2j+1}+\frac{2r^{41}}{41(1-r^2)}+\frac{N_7(x)}{Q_6(x)}.
$$

Call the resulting score $\widehat J$. Multiply $C_*-\widehat J$ by $\prod_i(h+z_i)Q_6(x_i)$, where $x_i$ is evaluated at $z_i$. Its total degree in the eigenvalues is at most 24, each individual degree is at most 10 and the edge degree in $u$ is at most two.

### Charts on the unit cube

For S choose $y=a/2$ or $(1+a)/2$ on branches 0 and 1. Set $w=c_0\min(y,1-y)$ and $z_1=y+v/(1-v)$. Use $(z_2,z_3)=(y,w)$ on T and $(w,y)$ on R. Clear by $(1-v)^{10}$. For G0, where $z_2\le1/2$, use T0. Otherwise take $U=q/p$, $V=pq/(p+q)$. These are positive and at most one. Use $(U,V)=(a,av)$ in G1 and $(av,v)$ in G2. Both use

$$
z_1=(1+V(1+U)/U)/2,\quad z_2=(1+V(1+U))/2,\quad z_3=c_0(1-V)/2.
$$

Cancel common factors and clear G2 by $a^{10}$. The polynomial extends to the limiting faces. Degree bounds in $(a,v,c_0)$ are $(24,10,10)$ for S and G0, $(34,24,10)$ for G1 and $(20,34,10)$ for G2.

### Two exact implementations

In a tensor Bernstein basis on the three chart variables, retain the edge polynomial $A(1-u)^2+2Bu(1-u)+Du^2$ at each index. Requiring $A,D>0$ and either $B\ge0$ or $B^2<AD$ proves strict positivity there. Nonnegativity and partition of unity of the basis prove positivity everywhere in the box. Otherwise bisect and require both children to pass.

The expansion verifier forms the power polynomial, converts to Bernstein coefficients and rounds toward negative infinity after a common positive scaling. Midpoint averages are also rounded down. All stored coefficients remain lower bounds. The second program interpolates the original diagonal trace expression using rational grid nodes $j/48$, $1\le j\le m+1$ at degree $m$, and $0,1/2,1$ on the edge. It subdivides with exact integers. The programs use the same analytic domain and log bound. Counts below are in edge order 12, 13, 23 for G. The schedules differ on G0.

| Chart | Expansion leaves | Interpolation leaves |
| --- | ---: | ---: |
| T0, T1 | 7, 87 | 7, 87 |
| R0, R1 | 7, 117 | 7, 117 |
| G0 | 6, 6, 1 | 7, 7, 1 |
| G1 | 166, 35, 35 | 166, 35, 35 |
| G2 | 1, 61, 1 | 1, 61, 1 |

These computations establish $C_G=1.3658515755$ and $C_S=1.2531357075$ as valid upper bounds for their respective scores. Neither proof uses a restriction to reachable states.

### Proof of Theorem 3 and the model estimate

Every increment below a G hit is trace-free, hence the covariance sum in §6 is nonnegative. Thus $B-A\ge-C_G$. For S in the finite model each increment annihilates a normal. Its eigenvalues are $v,-v,0$, so its square is $v^2$ times a plane projector. The trace of $Z$ on any plane is at least one at an S hit. This gives $B-A\ge-C_S$.

Apply these inequalities under scaling. Maximizing $\ell X-C_G\ell^3$ gives $Y\ge c_G X^{3/2}$. Similarly, $B\ge c_S A^{3/2}$ in the finite model. The argument applies directly to physical trees with the extra column condition.

## 8. A stronger physical transfer

### Proof of Theorem 4

In the physical calculation let $F=H'-H$. Symmetry and zero trace give absolute eigenvalues $v+d,v,d$ where $v\ge d\ge0$. At an S hit with least eigenvector $e$, the matrix $2Z-I$ dominates $(1-2z_3)(I-2ee^\top)$. As $0\le1-2z_3\le1$, its trace against $F^2$ is at least $-2vd$. Retain the last term in the identity

$$
2vd=d\sqrt{2|F|^2-3d^2}-d^2.
$$

Let $M=E\sum d^2$ over the whole prepared tree. Martingale orthogonality gives $E\sum|F|^2=A$. Extending the loss to all increments and applying Cauchy–Schwarz yields

$$
E\sum 2vd\le\sqrt{M(2A-3M)}-M.
$$

We use the auxiliary inequality $M\le(11/3)\ell B$ from [4, §10]. To recall its proof, put $D=Q+pN/\ell$ and $\mathcal W=\operatorname{tr}[(P+H/3)H^2]$. Both $D$ and $D+F$ are positive semidefinite of trace $1/\ell$. Here $d$ is the least absolute eigenvalue of $F$, distinct from the drift in §2. Expansion using the physical cost in §3 gives

$$
E_c d^2/\ell\le E_c\operatorname{tr}[(D+F/3)F^2]=C+E_c\mathcal W'-\mathcal W.
$$

At the root of each physical copy $P+H/3=(2P+Q)/3\succeq0$, so $\mathcal W\ge0$. At leaves it is $-2\operatorname{tr}(H_T^3)/3$. The cubic test of [4, §10] with $K=\gamma=0$, $b=2/3$ gives $E\operatorname{tr}[(H_T)_+^3]\le4B/3$ by the leaf maximizer $Z=3(H_T)_+/2$. Indeed take $\gamma$ down to zero in §5 at fixed $h$. Coercivity is uniform, so the values converge and the split inequality persists. At a leaf each positive-$\gamma$ optimizer commutes with $H_T$ by symmetry. In the limit the scalar derivative gives the stated optimizer and value $-3\operatorname{tr}[(H_T)_+^3]/4$. The prepared root value is zero. Since $-\operatorname{tr}H_T^3\le3\operatorname{tr}[(H_T)_+^3]$, summation gives the asserted estimate. The preparation contributes zero to $M$ because every such increment has a null direction. Physical cuts still satisfy the identities of §3. In particular $D+F=Q_i+p_i N/\ell$ on selected edges.

Now $|F|^2\ge6d^2$, and $g_0$ increases up to $1/6$. Thus $M/A\le u$ with $u$ as in Theorem 4. Substituting the physical scaling gives $Y\ge\ell X[1-g_0(u)]-C_S\ell^3$. Maximization in $\ell$ proves the result. Along any sequence with bounded $R$, $Y/X=R\sqrt X$ tends to zero. At $X=10^{-7}$ the improved bound is above 0.32986722357, compared with 0.32967172773… in [4].

## 9. How far the scalar comparisons can go

Allow real $K,b$ and replace the logarithmic term by any finite sum with $h_j>0$ and $\gamma_j\ge0$. A uniform bound on either full domain forces $b\ge1/3$. Indeed for $z=(T,1/2,1/2)$ and $d=(T+1)(2,1,0)/3$ the cubic coefficient in $J$ is $(1-3b)/9$.

For each profile average scores over its own list of points. Brackets mean the sum over coordinates followed by the weighted average. Choose positive weights summing to one with $\langle 2zd-z^2\rangle=0$. The average is

$$
c_0+b\beta+2\sum_j\gamma_j L(1/h_j),\qquad \beta=\langle z^3/3-z^2d\rangle,
$$

$$
c_0=\langle -z^3+z^2+(3z^2-2z)d+(1-2z)d^2\rangle,
$$

$$
L(y)=\langle\log(1+zy)-dy/(1+zy)\rangle.
$$

### The five points

For S take $z=(x,t,1-t)$ and $d=(a,1+x-a,0)$, in the displayed order. The first coordinate is largest. The other two need not be sorted. Normalization and cancellation determine both weights.

| Point | x | t | a |
| --- | ---: | ---: | ---: |
| S1 | 1.4721564785 | 0.14261703 | 0.2360321 |
| S2 | 0.76966517 | 0.60862712 | 0.78291135 |

For G the first weight is 0.36283020778. Normalization and cancellation determine the other two. Write $\tau=\sum z_i$.

**G1.** Set $x=1.22230179$, $z=(x,x,3/4-x/2)$ and $d=(0,0,\tau)$.

**G2.** Set $v=1.69305456$, $t=0.87220390$ and $a=0.66255124$. Take $z=(v,t,1/2-(v-1/2)(t-1/2)/(v+t-1))$ and $d=(a,0,\tau-a)$.

**G3.** Set $x=0.73129318$, $z=(x,x,3/4-x/2)$ and $d=(\tau/2,\tau/2,0)$.

All three G triples satisfy $p\ge q>0>w$ and $pq+w(p+q)=0$ in the notation of §6. Thus both families of points lie on the corresponding stopping surfaces.

### A simultaneous inequality for all log scales

For either set of weights, direct rational arithmetic gives $\beta>0$. To control all possible $h_j$ at once, clear $L'(y)$ by the product of $(1+zy)^2$ over every coordinate of every point, retaining multiplicities. The coefficient signs in ascending order, including leading zeros, are

| Profile | Signs from degree zero upward | Bracket for larger root |
| --- | ---: | ---: |
| S | 00++---+++++ | (0.6, 0.8) |
| G | 00+++++----+++++++ | (1.1, 1.4) |

Each numerator has two sign changes. The derivative starts positive, is negative at the left bracket endpoint and positive at the right. Descartes' rule gives precisely two positive roots. Only zero and the larger root can minimize $L$ on the nonnegative axis.

After 60 exact bisections let $[p,q]$ enclose the larger root. In each summand replace the logarithm by the lower bound

$$
2\sum_{k=0}^{31}\frac{1}{2k+1}\left(\frac{zp}{2+zp}\right)^{2k+1}
$$

and subtract $dq/(1+zq)$. The weighted lower bounds are greater than $1.6\cdot10^{-12}$ for S and $8.0\cdot10^{-13}$ for G. These are strict rational comparisons. As $L(0)=0$, every allowed logarithmic term contributes nonnegatively.

It follows that any full-domain certificate requires $C\ge c_0+\beta/3$. Combined with §7 this gives the following bounds on the infimum of the uniform comparison constants.

| Profile | Lower bound for best C | Certified upper bound |
| --- | ---: | ---: |
| S | 1.25313570738 | 1.2531357075 |
| G | 1.36585157540 | 1.3658515755 |

The resulting intervals for $2/\sqrt{27C}$ both have width below $2\cdot10^{-11}$. This is a limitation of a pointwise method on an enlarged set. A bound that uses the joint law of stopping states need not satisfy this limitation. The next sections examine whether enlarging the set is the main source of the gap for these particular profiles.

## 10. A necessary test for local feasibility

A point on the scalar surface need not come from a matrix optimizer. Here $Z$ is positive definite, but $T=Z-H$ may be singular. Fix a unit eigenvector $e=e_i$ of $Z$ and write $a=e^\top T e>0$, $\tau=\operatorname{tr}T=\sum z_j$, $r_j=1/(h+z_j)$ and $r=r_i$. For a single-log profile set

$$
D_j=K+(1-b)z_j+\gamma(2rr_j-r^2),\qquad m=\max_{j\ne i}D_j,
$$

$$
\Delta=\max_j|r_j-r|,\qquad \beta=m-2a+\gamma\Delta^2(\tau-a)/a.
$$

**Proposition.** Every such maximizer with $Q\succeq0$ satisfies

$$
D_i-a+\frac{(\beta_+)^2}{4a}\ge0.
$$

**Proof.** In §5 the direction $-T$ is feasible for a small positive step, so $\operatorname{tr}(MT)\le0$. Positivity gives $MT=0$. Put $L=U-rI$, $W=S-2\gamma rU+\gamma r^2I$ and $D=\operatorname{diag}(D_j)$. Then $WT+TW=M+2\gamma LTL$, $Q=W+D-T$, and $Le=0$.

Write $w=Te=ae+x$ with $x$ orthogonal to $e$, $s=|x|^2$, and set $w(t)=T\exp(-tT)e$. Then $Mw(t)=0$ and $w(t)$ tends to zero even on a singular deficit. Integrating the derivative of $w(t)^\top Ww(t)$ gives

$$
w^\top Ww=2\gamma\int_0^\infty (Lw(t))^\top T(Lw(t))\,dt.
$$

On the perpendicular plane the compression of $T$ has norm at most its trace $\tau-a$. Subtract $a\exp(-at)e$ inside $L$. For any eigenvalue $u\ge0$ of $T$, the integral of $(u\exp(-ut)-a\exp(-at))^2$ equals $(u-a)^2/[2(u+a)]$. Spectral summation gives $w^\top Ww\le\gamma(\tau-a)\Delta^2 s/a$.

Finally $w^\top Dw\le a^2D_i+ms$ and $x^\top T x\ge s^2/a$ by Cauchy–Schwarz. Hence $0\le w^\top Qw\le a^2(D_i-a)+\beta s-s^2/a$. Maximize in $s\ge0$ and divide by $a^2$.

For the earlier S profile [4], the left side decreases in $a$ and is already negative at $a=0.783$ for $z=(0.770,0.609,0.391)$. This excludes its nominal $0.786$ witness. It does not exclude the new S points.

## 11. Which matrix states can a tree reach?

A target is **reachable** if some finite admissible tree visits it with positive selected probability. The path, the depth and all sibling continuations may be chosen. This definition places no upper bound on expected cost and no first-hit requirement. Write $U=\operatorname{ran}Q_0$ for the starting budget range. A symmetric matrix is supported on $U$ if its range lies in $U$.

### Theorem 5. Support characterization

Start at a valid node $(P_0,H_0)$ with budget $Q_0$. For the full finite model a target $(P_*,H_*)$ is reachable precisely when

$$
\operatorname{tr}H_*=0,\qquad Q_*=P_*+H_*\succeq0,
$$

$$
Q_*\ \text{and}\ P_*-P_0\ \text{are}\ \text{supported}\ \text{on}\ U.
$$

For an unrestricted physical subtree at fixed $\ell$, impose also $p_*=1-\ell\operatorname{tr}P_*\in(0,1]$ and the corresponding identity at the starting node. These conditions are again necessary and sufficient. In particular, a positive definite budget imposes no further range restriction. If $Q_0=0$ the only selected continuation is the unchanged state.

**Necessity.** In the model $E_c Q'=Q-dN$. Therefore every child budget is supported on the parent range. For a vector $v$ in the parent kernel we have $Q'v=Qv=0$. Multiplying their difference by $n^\top$ and using the column condition gives $\xi n^\top v=0$. Thus every nonzero change in $P$ is supported on the same range. In physical trees the budget identity of §3 gives both restrictions directly. A change in fraction produces a nonzero variance term. Iterate along the selected path.

**Completion.** Any admissible budget can be exhausted by coats along its eigenvectors with their eigenvalues as sizes. This leaves $H$ unchanged and ends with $P=-H$. Physically the continuing fraction increases to one. In the constructions below, every off-path positive sibling is completed this way.

**Model sufficiency.** When $U$ is nonzero, first increase $P$ on $U$ by a large scalar multiple of its projector. Use one axis of $U$ at a time. Pair each positive increment with a small negative increment at unchanged field and choose weights so the mean increment vanishes. The negative sibling remains positive on $U$ and the designated branch has positive probability.

At the enlarged $P$, the required change $H_*-H_0$ is trace-free and supported on $U$. Diagonalize it there. Write it as a sum of transfers between pairs of axes, each adding a positive amount to one diagonal entry and subtracting it from another. Give each transfer an opposite sibling of equal weight, using a perpendicular normal. The initial enlargement can be chosen to keep every one of these finitely many budgets positive on $U$ and the enlarged $P$ above $P_*$. Finish the designated path by coats realizing the positive semidefinite difference in $P$. The endpoint budget is $Q_*$, so every intermediate budget is nonnegative. In rank one no transfer is needed.

### Physical sufficiency

Let $p$ be the present fraction, with $0<p<1$ and budget positive definite on $U$. Prescribe a child $p'\in(0,1]$, $P'=P+(p-p')N/\ell$ and any supported $Q'\succeq0$ of trace $(1-p')/\ell$. Use a unit normal in $U$. For raw share $s$ of this child, set

$$
p''=(p-sp')/(1-s),\qquad P''=P+(p-p'')N/\ell,
$$

$$
(1-s)p''Q''=pQ-sp'Q'-\frac{s(p-p')^2}{(1-s)\ell}N.
$$

For sufficiently small $s>0$ we have $0<p''<1$ and a positive sibling budget on $U$ by continuity. Taking traces gives $\operatorname{tr}Q''=(1-p'')/\ell$. Subtracting the averaged $P$ terms recovers the selected martingale identity for $H=Q-P$. This permits arbitrary supported choices of the next budget with the required trace.

For $p_*<1$ diagonalize $\ell(P_*-P_0)$ on $U$. Repeat its list of signed spectral increments $m$ times, scaling each by $1/m$. At cycle boundaries the fractions interpolate linearly between the endpoint fractions. Within a cycle the deviation from its start is at most the sum of absolute eigenvalues divided by $m$. Choose $m$ large enough to stay in $(0,1)$. Give each interior state a scalar budget on $U$ with the required trace, and use $Q_*$ at the last step. A zero-change step can alter $Q$ at unchanged fraction.

For $p_*=1$ first reach $P_*+(1-p_0)N/\ell$ with budget $(1-p_0)N/\ell$ and fraction $p_0$. One coat then yields the target. These arguments complete the proof.

### Corollary. Three fixed axes

If all normals must lie on three prescribed orthogonal axes, require in addition that $Q_0$, $Q_*$ and $P_*-P_0$ be diagonal in that frame. These conditions are exact. Iterating the budget recursions to zero leaves expresses each budget as a nonnegative combination of the three axis projectors. Changes in $P$ are diagonal as well. Conversely $U$ is now a coordinate subspace and $H_*-H_0$ is diagonal. Every enlargement, transfer, signed increment and completion above can use the prescribed axes. For a transfer take the third axis as normal.

## 12. Sharp probabilities on monotone paths

Call a tree monotone if $P'\preceq P$ on every selected edge. A physical tree with this property has only coats and splits at unchanged fraction. Indeed the fractions on selected edges cannot decrease, and their raw average is the parent fraction. With two positive children both fractions must be unchanged. With a pure phase-two sibling the martingale fixes the continuing field. At unchanged fraction physical splits need not fix a normal column.

### Theorem 6. An arbitrary starting budget

In either monotone class the exact reachability conditions are those of Theorem 5 together with $P_*\preceq P_0$. Put $D=P_0+H$ and $D_*=P_0+H_*$. On $U=\operatorname{ran}Q_0$ let $\lambda_i$ be the eigenvalues of

$$
L=Q_0^{-1/2}D_* Q_0^{-1/2}.
$$

All inverses act on $U$ only. For $U\ne0$ the largest selected probabilities of ever visiting the specified target are

$$
m_{\rm model}=\prod_{i:\lambda_i>1}\lambda_i^{-1},\qquad m_{\rm physical}=1/\max_i\lambda_i.
$$

The first formula also holds for elementary trees and their physical lifts. An empty product is one. For $U=0$ only the starting state is accessible, with probability one. Physical raw mass relative to the starting node equals $p_0m/p_*$. These formulas do not cover arbitrary signed steps.

**Upper bounds.** The supported matrix $D=Q+(P_0-P)$ is a positive semidefinite martingale starting at $Q_0$. Stop at first visit or at a leaf. Nonnegativity on the complement gives $mD_*\preceq Q_0$. This proves the physical bound. The identity $\operatorname{tr}D_*=\operatorname{tr}Q_0$ implies either $L=I$ or some $\lambda_i>1$ and some $\lambda_i<1$.

In the model choose columns of $V$ equal to $Q_0^{-1/2}u_i$ for the orthonormal eigenvectors of $L$ with $\lambda_i>1$. There are at most two such columns. With no columns the bound is trivial. Otherwise $\det(V^\top D V)$ is a nonnegative supermartingale.

For one column this determinant is affine. With two, the quadratic coefficient along a centered binary split is the determinant of the compressed increment. Each field increment is trace-free and kills the normal, hence has eigenvalues $v,-v,0$. Congruence to a plane leaves at most one positive and one negative eigenvalue. The quadratic coefficient is nonpositive. Stopping gives the model bound, since the determinant starts at one and equals the product of the selected $\lambda_i$ at a visit.

### Attainment with a fixed column at each split

Use all eigenvectors $u_i$ of $L$ on $U$. Write $Q_0^{1/2}u_i=\sqrt{a_i}v_i$ with $v_i$ unit and $a_i>0$. Then

$$
Q_0=\sum_i a_i v_iv_i^\top,\qquad D_*=\sum_i a_i\lambda_i v_iv_i^\top.
$$

No orthogonality of the $v_i$ is required. At fixed $P=P_0$ transfer coefficients from donors with $\lambda_i<1$ to receivers with $\lambda_i>1$. The totals match by the trace identity. On the desired path never transfer more than the remaining excess at the donor or the remaining need at the receiver.

If the current receiving coefficient is $a$ and the desired increase is $t$, give this child probability $a/(a+t)$. The other child reverses the transfer by amount $a$, leaving that receiver zero. Both budgets are nonnegative. The change is proportional to $v_i v_i^\top-v_j v_j^\top$ and kills any normal perpendicular to the two directions. The probabilities for each receiver telescope to $1/\lambda_i$. Exhaust discarded siblings by coats.

Upon reaching $H_*$ remove $P_0-P_*$ by spectral coats. Every intermediate budget is $Q_*$ plus the unspent part. This also deals with $D_*=Q_0$ without transfers. All these operations have physical lifts. The model maximum is therefore attained even in the elementary subclass.

### Attainment without a column constraint

For $m=1/\max_i\lambda_i<1$, at unchanged physical fraction use two budgets $D_*$ and $(Q_0-mD_*)/(1-m)$ with shares $m,1-m$. Both are nonnegative of trace $\operatorname{tr}Q_0$. Complete the second child and apply the same final coats to the first. When $m=1$ only the coats are needed. This proves the second formula. Under the fixed-axis conditions of §11 both formulas still hold. The simultaneous diagonal form permits coordinate choices throughout.

## 12. Examples and special cases

### Noncommuting budgets

Let $v_1=e_1$, $v_2=(3,4,0)/5$ and $v_3=e_3$. Use the following coefficients of $v_iv_i^\top$ in the two budgets, with $P_*=P_0=Q_0$ and $H_0=0$.

| Matrix | First | Second | Third |
| --- | ---: | ---: | ---: |
| $Q_0$ | 1 | 1 | 2 |
| $D_*$ | 2 | 3/2 | 1/2 |
| Generalized eigenvalues | 2 | 3/2 | 1/4 |

The two matrices do not commute. Both have trace four. The model maximum is $1/3$, whereas the physical maximum under monotonicity is $1/2$. The difference comes from the ability to change the normal column at fixed fraction. This node can itself be reached from $5I$ by coats, since the largest eigenvalue of $Q_0$ is at most its trace.

For a singular example keep only the first two directions and use coefficient pairs $(1,1)$ and $(2,0)$. The generalized eigenvalues on the range are $2,0$ and both probabilities are $1/2$. The null direction cannot be used to increase either probability.

### Scalar root and the S2 field

If $P_0=rI$, $H_0=0$ and $r>0$, the model formula becomes $\prod_{h_i>0} r/(r+h_i)$, with $h_i$ the eigenvalues of $H_*$. The physical monotone formula is $r/(r+\max_i h_i)$. When just one eigenvalue is positive, these agree.

With $r=5$ the second S point in §9 has field

$$
H_*=\operatorname{diag}(-0.01324618,-0.37812670,0.39137288).
$$

Transfer 0.01324618 from coordinate one to three, then 0.37812670 from two to three. The successive successful probabilities multiply to

$$
\frac{5}{5.01324618}\cdot\frac{5.01324618}{5.39137288}=\frac{5}{5.39137288}.
$$

Set the entries of $P$ to $\pi(z_i)$ by coats in order three, one, two. The selected mass is about 92.74 percent. With $f=1/2$ and $\ell=1/30$ the path occupies about 49.06 percent of the material by volume. The difference reflects the higher local phase fraction at the target.

## 13. First hits and their costs

### Theorem 7. All five near-extremal points are accessible

For each point in §9 use its matching profile in §5. Put $Z=\operatorname{diag}(z)$, $T=\operatorname{diag}(d)$, $H_*=Z-T$, $P_*=\operatorname{diag}(\pi(z_i))$. From the same root $P_0=5I$, $H_0=0$, each target separately occurs as a first hit of the appropriate surface on a positive-probability path. This holds in the finite model and for physical laminates with $f=1/2$, $\ell=1/30$.

**Proof.** Direct rational substitution gives $\pi(0)<5$ and all diagonal entries of $Q_*$ positive. Apply Theorem 6. On a diagonal path the unique optimizer is diagonal by invariance under sign changes. Its scalar derivative is $-2(z_i-H_i)(P_i-\pi(z_i))$. Thus the optimal coordinate is the larger of $0,H_i$ and the nonnegative solution of $\pi(z)=P_i$ when that solution exists. This proves the claimed endpoint optimizer.

Do the transfers first and the coats last. Throughout transfers, each positive part of $H_i$ is at most its final positive part. During coats the optimal coordinates never exceed their target values. For S leave coordinate two to the last coat. It has $d_2>0$, so before the endpoint its optimizer is strictly below $z_2$. The sum of coordinates two and three is then less than one, which bounds the sum of the two smallest from above.

For G leave any index with $d_i>0$ for last. At the endpoint the diagonal matrix with entries $1/p,1/q,1/w$ is trace-free, has no zero entry and gives zero in the stopping form by §9. Prior to that endpoint the same test gives a strictly negative value since at least one optimal coordinate is smaller and none larger. The endpoint form is nonnegative by $pq+w(p+q)=0$ and the positive pair sums. These arguments apply on the entire distinguished segments.

| Point | Selected mass | Raw mass | Minimum budget entry |
| --- | ---: | ---: | ---: |
| S1 | 0.68441831 | 0.35323695 | 4.714 × $10^{-8}$ |
| S2 | 0.92740757 | 0.49064215 | 4.363 × $10^{-8}$ |
| G1 | 0.64571053 | 0.34059308 | 0.233129 |
| G2 | 0.70596850 | 0.36592937 | 0.039614 |
| G3 | 0.92861661 | 0.49135400 | 0.010167 |

The table gives probabilities for the distinguished branches of the original elementary trees, before any optional refinement of other edges in §6. The maxima concern visits to a specified orientation. The next construction uses several orientations.

## 13. Joint first-hit distributions

### Theorem 8. The comparison weights are attainable up to permutation

For each profile, any probability vector on its points in §9 is the first-hit law of one elementary tree if simultaneous permutations of all target coordinates are identified. The same statement holds physically at $f=1/2$ and $\ell=1/30$. In particular the weights used to prove the two limits in §9 are attainable. Each profile uses its own tree.

**Proof.** At $(5I,0)$ choose the label with the prescribed probabilities using binary splits between copies of the same state. Drop zero weights. For each label use two further splits at $P=5I$ to generate permutations of the required field with total selected probability one.

Write its entries as $(a,c,e)$ where $a,c$ have the same sign and $e=-a-c$. First split equally to $(a,-a,0)$ and $(-a,a,0)$ with normal $e_3$. From the former go to $(a,c,e)$ or $(a,e,c)$ with probabilities $c/(c-e)$ and $-e/(c-e)$, fixing coordinate one. On the other branch exchange coordinates one and two throughout. The last entry averages to zero since $ce-ec=0$, and the middle one to $c+e=-a$. Every budget is positive by the endpoint checks of Theorem 7 and convexity.

It remains to check the open segments. At $P=5I$ the optimizer is the positive part of the diagonal field. When $a>0$, the positive parts on a segment are bounded coordinatewise by those at its designated endpoint. The tests of Theorem 7 give strict negativity. When $a<0$ the label is S2 or G3. At both endpoints of each split the sum of the positive parts is below $1/2$. By convexity this persists on the whole segment. Thus S and G are both strictly negative there.

Apply the coats of Theorem 7 in the corresponding permuted order, then exhaust each budget after its first hit. All the selected paths reach their targets. No sibling crosses early in this construction. The diagonal permutations can equally be implemented by proper rotations using sign changes.

| Profile | First weight | Second weight | Third weight |
| --- | ---: | ---: | ---: |
| S | 0.44798783 | 0.55201217 | — |
| G | 0.36283021 | 0.05742103 | 0.57974876 |

These are the rounded weights of §9. Closing the budgets by three coats gives 56 pure leaves for S and 84 for G. Eight and twelve respectively belong to the selected phase. Reconstructing the Haar fields from the pure leaves recovers every target and both moments exactly.

## 14. The cost of continuing after a hit

### Theorem 9. Changing the frozen matrix

Let $(P,H)$ be a hit with optimizer $Z$, budget $Q$ and full score $J_*=|H|^2+\Psi_Z(-H,H)$. Keep the original test up to the hit. Below it choose any symmetric $W$ for which $\operatorname{tr}[(2W-I)F^2]\ge0$ for every allowed field increment $F$. The sum of the two smallest eigenvalues of $W$ must be at least one for the model S test. For G use the nonnegative trace-free quadratic form from §6. Positivity of $W$ itself is unnecessary.

In the stopping-law average that bounds $A-B$, this hit can be assigned the score $J_*-\Delta$ in place of $J_*$, where

$$
\Delta=\operatorname{tr}[Q[(Z-H)^2-(W-H)^2]].
$$

**Proof.** Write $B_c$ for the expected remaining cost conditional on the hit and $A_c$ for the conditional second moment at the leaf. Sum the frozen square inequality of §6 using $W$. Martingale orthogonality and nonnegativity of the covariance term give

$$
B_c-A_c\ge 2\operatorname{tr}(WQH)-\operatorname{tr}(W^2 Q)-|H|^2
$$

$$
=\operatorname{tr}[Q[H^2-(W-H)^2]]-|H|^2.
$$

Let $E_s$ average over the selected stopping law of §6, including misses. Write $B_p$ for the expected prefix cost. Summing the split lemma through the prefix gives $B_p\ge-E_s\Psi_Z(P,H)$ after averaging over the stops. This bound can fail on an individual path. Since $A=E_s A_c$ and $B=B_p+E_s B_c$,

$$
B-A\ge E_s[B_c-A_c-\Psi_Z(P,H)].
$$

Inside this expectation use $\Psi_Z(P,H)-\Psi_Z(-H,H)=\operatorname{tr}[Q[H^2-(Z-H)^2]]$. The conditional inequality above now bounds the integrand below by $-J_*+\Delta$ at the chosen hit. Elsewhere retain $W=Z$ and use the original miss calculation. The trace identities require only symmetry and cyclicity.

For example, with the S profile of §5, coat from $(5I,0)$ to $P=(0.1,0.1,5)$ in diagonal notation. At fixed $P$ transfer $2.5$ and then $0.5$ from axis three to axes one and two, with respective probabilities $1/26$ and $1/6$. Reverse $0.1$ on each failure as in §12. Complete failures by coats. On success $H=(2.5,0.5,-3)$. Coat axis two to $P_2=\pi(1)$. This first S hit has $Z=(2.5,1,0)$. The path cost is below $0.148$ while $-\Psi_Z(P,H)>1.78$ (review/prefix.py).

One can minimize the weighted squared distance $\operatorname{tr}[Q(W-H)^2]$ over the allowed frozen matrices. The admissible set is an intersection of closed half spaces. If $Q$ is positive definite the objective is coercive and strictly convex, so there is a unique minimizer. A feasible trial matrix suffices for a rigorous gain.

This argument uses S in the finite model or with the extra physical column condition. The G argument works for unrestricted physical trees. No stronger transfer to general physical S paths is asserted here.

## 14. Quantitative exclusion near equality

### Five rational tests

For the points in Theorem 7 take $W$ diagonal in the same frame. Use entries $(x,y,1-y)$ for S and the following triple for G,

$$
(x,y,1/2-(x-1/2)(y-1/2)/(x+y-1)).
$$

| Point | x | y | Strict lower bound for gain |
| --- | ---: | ---: | ---: |
| S1 | 1.505 | −0.505 | 0.3929 |
| S2 | 0.770 | 0.568 | 0.0028 |
| G1 | 1.440 | 1.440 | 0.0653 |
| G2 | 1.994 | 1.135 | 0.0697 |
| G3 | 0.687 | 0.687 | 0.00082 |

All pair sums satisfy the S requirement in the first two rows. In the G rows the signed entries have positive pair sums and the determinant on the trace-free diagonal plane is zero, as in §6. This verifies feasibility. The gains follow by rational evaluation of $\sum_i Q_{ii}[d_i^2-(W_{ii}-H_{ii})^2]$. They are unchanged by simultaneous rotations of the whole state and the test.

For one profile let $m_i$ be the selected mass of stops on the full rotation orbit of point $i$ in the refined tree of §6. At a cut this uses the intermediate shares, conditioned on the selected phase in the physical case. The share of an original branch can differ. Denote the last column by $\eta_i$. The orbits are disjoint within a profile. For every tree in the corresponding class of Theorem 9,

$$
B-A+C_*\ge\sum_i m_i\eta_i.
$$

Indeed the earlier score bound holds at every other stop. This estimate controls a union of orientations, including continuously varying choices across a sequence of finite trees. A sequence with $B-A$ tending to $-C_*$ must assign vanishing mass to every one of these orbits. The same holds on sufficiently small fixed neighborhoods of the orbits among hits, with half the displayed gains. Use continuity of $Z$, continuity of the gain for each fixed trial matrix and compactness of the rotation orbit.

In Theorem 8 each designated hit is already a node, so the cut leaves its mass unchanged. For the precise weights of §9 and the full rational gains, the expected improvement is greater than 0.17757 for S and 0.02819 for G. Thus even exact realization of those stopping laws leaves a quantitative gap for every continuation. This conclusion concerns these laws. The best uniform coefficient over all laws remains open.

## 14. Visiting one orientation at high mass

### What high mass forces elsewhere

Suppose a specified nonzero field $H_*$ is reached with selected probability $m$ from $H_0=0$. On the event of a visit, the terminal field has conditional mean $H_*$. On the complement the mean must be $-mH_* /(1-m)$. Jensen's inequality gives

$$
A\ge\frac{m}{1-m}|H_*|^2.
$$

The cubic estimate used in §8 and convexity of the sum of the positive eigenvalue cubes give a second constraint,

$$
B\ge\frac{3}{4}\left[m\operatorname{tr}(H_*)_+^3+\frac{m^3}{(1-m)^2}\operatorname{tr}(H_*)_-^3\right].
$$

Here the negative part is taken positive. Convexity follows, for example, by maximizing the sum of the scalar convex function $(t_+)^3$ of diagonal entries over orthonormal bases. Scalar Jensen on the spectral weights proves that an eigenbasis attains the maximum.

At the maximal S2 probability the last inequality alone forces $B>6.17$. As an illustration, if $A\le3C_S$ and $B\le2C_S=2.506271415$, substitution bounds the selected mass of the specified S2 field by 0.892 and of S1 by 0.3613. These are bounds for a fixed orientation. The argument does not apply to a union of rotations with the same constants.

### Comparing the tests

For the profiles in §5 the two S scores exceed 1.25313570741 and all three G scores exceed 1.36585157540. The exact comparisons use 40 terms of the positive log series and a geometric tail. Theorem 8 therefore leaves less than $10^{-10}$ of improvement in each uncorrected score bound even when all probability is required to lie on genuine first hits.

Theorem 9 changes the score. We next solve its local optimization and derive a different uniform estimate. The stronger estimate rules out approaching the original baseline constants globally.

## 15. The continuation problem

Let $Q=P+H\succeq0$ be the budget at a node. All matrix variables are real symmetric of size three. The field $H$ has trace zero. Write $\langle X,Y\rangle=\operatorname{tr}(XY)$ and $|X|^2=\langle X,X\rangle$. We first solve the original local problem

$$
m(Q,H)=\inf_W\operatorname{tr}[Q(W-H)^2].
$$

Require $\operatorname{tr}[(2W-I)F^2]\ge0$ for every allowed symmetric increment $F$. Model increments are trace-free and annihilate some unit vector. In G we allow every trace-free increment. The gain in Theorem 9 has supremum $\operatorname{tr}[Q(Z-H)^2]-m(Q,H)$, where $Z$ is the prefix optimizer.

### Two cones

Set $U=W-I/2$, $D=H-I/2$. In these coordinates the admissible sets are closed convex cones

$$
K_S:\quad (\operatorname{tr}U)I-U\succeq0,\qquad K_G:\quad \operatorname{tr}U\ge |U|.
$$

For S, a nonzero increment has eigenvalues $a,-a,0$. Its square is $a^2$ times a plane projector. The least trace of $U$ on a plane is the sum of its two smallest eigenvalues.

For G let $u_i$ be the eigenvalues of $U$. On the diagonal trace-free subspace the quadratic form is $\sum u_i x_i^2$ with $\sum x_i=0$. The trace of the orthogonal compression is $2\sum u_i/3$ and its determinant is $\sum_{i<j}u_i u_j/3$. Both are nonnegative precisely when $\sum u_i\ge\sqrt{\sum u_i^2}$. Testing $x=e_i-e_j$ gives nonnegative pair sums, which also control all off-diagonal increments.

### The weighted norm

Define $L(X)=(QX+XQ)/2$. The objective is $\langle U-D,L(U-D)\rangle$. In a basis diagonalizing $Q$ the operator multiplies entry $ij$ by $(q_i+q_j)/2$. This representation permits arbitrary relative orientations of $Q$ and $H$. In particular, it identifies exactly which entries have zero cost.

## 15. Singular budgets

### Theorem 10. Value and attainment

At ranks zero and one the infimum is zero and is attained for either cone. Rank zero is immediate. In rank one keep the first row and column of $D$ in a basis starting with the budget direction. Set the remaining block to $cI$ and let $c$ be sufficiently large. The G cone inequality then holds, and G is contained in S.

In rank two use the range of $Q$ first. Write $Q_R$ for its positive restriction, $D_R$ for the leading block of $D$, and $b$ for the off-diagonal column of $D$. Put

$$
t=\operatorname{tr}D_R,\qquad s=\operatorname{tr}(Q_R^{-1}),\qquad M_*=D_R+(-t)_+ Q_R^{-1}/s.
$$

For both cones the exact value is

$$
m(Q,H)=(-t)_+^2/s.
$$

If $t>0$ the minimum exists. For $t\le0$ the S minimum exists precisely when $b=0$. For $t\le0$ the G minimum requires both $b=0$ and $M_*=0$, which also suffice.

**Proof.** Write $U$ in blocks $M,v,c$. Put $a=\operatorname{tr}M$. The S cone requires $a\ge0$ from the last diagonal entry. If $a>0$, either cone allows any column $v$ for sufficiently large $c$, since the G condition is

$$
a+c\ge0,\qquad a^2+2ac\ge |M|^2+2|v|^2.
$$

When $a=0$, S forces $v=0$ by positivity of the last zero diagonal row, and G additionally forces $M=0$. In either case a sufficiently large $c$ works whenever these conditions hold.

The projected feasible set therefore has closure $a\ge0$. The cost is $\operatorname{tr}[Q_R(M-D_R)^2]+(v-b)^\top Q_R(v-b)$. Its unique minimizer on this half space is $(M_*,b)$ by completing the square. An inadmissible boundary block can be approached by adding a positive scalar tending to zero to $M_*$ and choosing $c$ separately for each step. The boundary conditions give the attainment claims.

## 15. Positive budgets and a singular example

### A reachable state without a minimizer

Take $Q=\operatorname{diag}(1,1,0)$ and $H$ with diagonal $(1,-1,0)$, symmetric entries $H_{13}=H_{31}=1/4$ and all other off-diagonal entries zero. Then $t=-1$ and $s=2$. The value is $1/2$ for both cones. Because $b$ is nonzero neither infimum is attained. With $P=Q-H$ we have $P\preceq5I$, so this is a reachable node by Theorem 6. Reachability here imposes no first-hit requirement.

### Theorem 11. Positive definite budgets

Suppose $q_{\min}>0$ and let $K$ be either cone. There is a unique minimizing $U$ by strict convexity and coercivity. An exact characterization and a convergent way to compute it are

$$
U\in K,\quad N=L(U-D)\in K^*,\quad \langle N,U\rangle=0,
$$

$$
U_{j+1}=\Pi_K[U_j-2L(U_j-D)/(q_{\min}+q_{\max})].
$$

Here $K^*$ uses nonnegative inner products. The first line is the variational inequality tested at zero, twice the solution and arbitrary cone elements. The same inequality is the fixed point condition for the second line. Orthogonal projection is nonexpansive, so the contraction factor is at most $\rho=(q_{\max}-q_{\min})/(q_{\max}+q_{\min})$. The error at step $j+1$ is at most $\rho |U_{j+1}-U_j|/(1-\rho)$ in exact arithmetic.

For S diagonalize the matrix to project. Removing off-diagonal entries in this basis preserves feasibility by averaging sign conjugations and decreases the squared distance. Project its eigenvalue vector onto the three pair-sum half spaces. Project onto each of the eight possible active equality sets and keep the closest feasible candidate. The true projection is on the list by stationarity on the smallest face containing it.

For G write the input as $aI/\sqrt3+V$ with $\operatorname{tr}V=0$, $b=|V|$. Keep it when $b\le\sqrt2 a$. Return zero when $a+\sqrt2 b\le0$. Otherwise put $x=(a+\sqrt2 b)/3$ and return $xI/\sqrt3+\sqrt2 xV/b$. These cases follow by projecting $(a,b)$ onto the planar sector $0\le b\le\sqrt2 a$.

## 15. Exact checks at the five earlier states

For any feasible $U$ and any $N\in K^*$ the following bounds follow from completing the square when $Q\succ0$.

$$
-2\langle N,D\rangle-\langle N,L^{-1}N\rangle\le m(Q,H)
$$

$$
\le\langle U-D,L(U-D)\rangle.
$$

The S dual consists of $(\operatorname{tr}E)I-E$ for $E\succeq0$. The defining linear map is invertible and self-adjoint. The G dual is $\operatorname{tr}N\ge\sqrt2 |N|$, obtained from the dual sector in §15. These tests certify the following optimal gains for the **original** five states of §§9 and 13. Each row uses its original budget and profile.

| State | Optimal gain, rounded | Primal and dual gap |
| --- | ---: | ---: |
| S1 | 0.392932917550 | 0 |
| S2 | 0.002803412567 | 0 |
| G1 | 0.065356776025 | 0 |
| G2 | 0.069746267675 | Below $10^{-38}$ |
| G3 | 0.000823647049 | 0 |

For S1 and S2 respectively take diagonal $U$ proportional to $(1,-1,1)$ and $(1,1,-1)$. Minimize along the indicated line and take $N=L(U-D)$. The supplied code verifies cone membership and exact equality in the two bounds.

For G take diagonal $U$ and $N$ along the respective directions

$$
(1,t,-t/(1+t)),\qquad (t^2,1,(1+t)^2).
$$

For each direction the optimal scale is a single quadratic calculation. G1 and G3 use $t=1$. For G2, bracket the zero of $N'_2-N'_3/(1+t)^2$ for $N'=L(U-D)$ by 72 rational bisections starting at $1/4,3/4$. The final primal and dual values themselves certify the gap, independently of any claim about uniqueness of a root.

These values quantify a local optimization only. A change of budget in a direction where $Z-H$ vanishes can leave the original stopping score unchanged while making a change of test expensive. The rest of the proof controls that expense uniformly.

## 16. The ingredients of the uniform bound

### Parameters for the continuation

In this part use $\lambda=1+k^2/(1-2k)$ and $c'=2/(\lambda\sqrt{27C})$.

| Test | k | C |
| --- | ---: | ---: |
| G | 0.0106 | 1.365120 |
| S | 0.0185 | 1.251250 |

Use the preparation and split lemma of §§5–6 with the following parameters. All finite decimals in the parameter tables are exact.

| Test | h | K | b | γ |
| --- | ---: | ---: | ---: | ---: |
| G | 0.819299 | −0.9625824 | 0.33333334 | 3.385377 |
| S | 1.573681 | −2.214709 | 0.33333334 | 13.635028 |

$$
\phi(z)=-Kz^2+bz^3/3+2\gamma[\log(1+z/h)-z/h],
$$

$$
\Psi_Z(P,H)=\operatorname{tr}[P(ZH+HZ-Z^2)+\phi(Z)+\phi'(Z)(H-Z)].
$$

Maximize over $Z\succeq0$ and $Z\succeq H$. The parameters $h,b,\gamma$ are positive as required. The optimizer is unique and continuous. Start with its value zero at the prepared root. Mark the first crossing edge detected by the endpoint rule in §6. Cut it at the first zero of the relevant stopping function. A terminal node left outside the cone is a miss. The expected prefix cost is at least the negative of the expected optimized value at the stops.

### The continuation inequality

At a stop let $B_c$ be the expected remaining cost and $A_c$ the conditional terminal second moment. For any fixed symmetric $W$ and increment $F=H'-H$, the frozen square inequality summed below the stop yields

$$
B_c\ge 2\operatorname{tr}(WQH)-\operatorname{tr}(W^2Q)+2E_c\sum\operatorname{tr}(WF^2).
$$

Here $E_c$ refers to the whole continuation, starting with the outgoing step of the stop. Indeed the linear terms telescope to $PH+E_c H_T^2$ inside the trace, and $E_c H_T^2=H^2+E_c\sum F^2$ by conditional centering. This also proves $A_c=|H|^2+E_c\sum|F|^2$.

## 16. Reserving part of the cost

### Why the scale matters

For a fixed $\lambda>1$ the conditional optimization changes. If the matrix multiplying the covariance term is $R_0=\lambda W$, the part depending on the new test is

$$
2\operatorname{tr}(R_0 QH)-\operatorname{tr}(R_0^2 Q)/\lambda
$$

$$
=\lambda\operatorname{tr}(QH^2)-\operatorname{tr}[Q(R_0-\lambda H)^2]/\lambda.
$$

Thus the results of §15 solve the rescaled local problem by replacing $H$ with $\lambda H$. For a uniform proof we need only a suitable feasible trial. The scale provides room to vary that trial without losing control of a large budget.

Work in an eigenbasis of the optimizer $Z$ with eigenvalues $z_i$. Choose a diagonal increment $D$ with entries $\delta_i$, and put $R_0=Z+D$, $T=Z-H$. Here $D$ denotes the perturbation only. With $k,\lambda$ from §16 require

$$
|\delta_i|\le k z_i,\qquad W=R_0/\lambda.
$$

Compared with the old frozen expression using $Z$, the new non-covariance part of $\lambda B_c-A_c$ changes by

$$
-2\operatorname{tr}(DQT)+\operatorname{tr}(QG_0),\qquad
$$

$$
G_0=[(\lambda-1)(Z^2+2ZD)-D^2]/\lambda.
$$

Every diagonal entry of $G_0$ is at least $[(\lambda-1)(1-2k)-k^2]z_i^2/\lambda=0$. Positivity of $Q$ gives $\operatorname{tr}(QG_0)\ge0$ with no bound on the size of $Q$.

The prefix cost is nonnegative, so multiplying it by $\lambda$ preserves its earlier lower bound. Since $\Psi_Z(P,H)-\Psi_Z(-H,H)=\operatorname{tr}[Q(ZH+HZ-Z^2)]$, combining prefix and suffix gives

$$
\lambda B-A\ge -E_{\rm stops} J_D+E\sum_{\rm after\ stop}\operatorname{tr}[(2R_0-I)F^2],
$$

$$
J_D=|H|^2+\Psi_Z(-H,H)+2\operatorname{tr}(DQT).
$$

A hit will use $R_0-I/2$ on the same cone boundary as $Z-I/2$.

## 17. Eliminating the unknown budget

### Stationarity identity

Whenever $D\ne0$ the certificate uses $Z\succ0$. Put $U=(hI+Z)^{-1}$, $S_0=P-KI+bZ$ and $M=S_0 T+T S_0-2\gamma UTU$. Differentiating the prefix test in $Z$ gives gradient $-M$. Every positive semidefinite perturbation is feasible, so $M\succeq0$. Since $Z$ is positive definite, subtracting a small multiple of $T$ is also feasible and forces $\operatorname{tr}(MT)=0$. Thus $M$ is supported on the kernel of $T$.

If $\Pi$ projects to that kernel, then $\Pi M\Pi=-2\gamma\Pi UTU\Pi\preceq0$. Consequently $M=0$, even when $T$ is singular. Setting $d_i=T_{ii}$ and $L_i=K+(1-b)z_i+\gamma/(h+z_i)^2$ gives

$$
(QT)_{ii}=d_i(L_i-d_i)-\sum_{j\ne i}|T_{ij}|^2.
$$

This follows by taking the diagonal of $M=0$ and using $Q=S_0+KI+(1-b)Z-T$. Only the diagonal of $QT$ is used. If $D=0$ no stationarity identity is needed.

### The corrected score

Let $F_0(z)=z^3-z^2-\phi(z)$ and $r_i=z_i+\delta_i$. Direct expansion yields

$$
J_D=\sum_i[-F_0(z_i)+(F_0'(z_i)+2\delta_i L_i)d_i+(1-2r_i)d_i^2]
$$

$$
\qquad +2\sum_{i<j}(1-r_i-r_j)|T_{ij}|^2.
$$

By the choices below, at either type of hit the pair sums $r_i+r_j$ are at least one. Thus the last sum is nonpositive. At misses $P=-H$, so uniqueness and invariance under sign changes in an eigenbasis of $H$ give simultaneous diagonalization. In a repeated eigenspace of $Z$ choose the basis to diagonalize $H$ there as well. The last sum then vanishes. The scalar domain is $d_i\ge0$, $\sum d_i=\sum z_i$ because $T\succeq0$ and $H$ is trace-free.

This reduction is uniform over relative orientations and over all ranks of $Q$. No assumption of diagonal laminate states enters the bound.

## 17. Admissible variations and simplex edges

Sort $z_1\ge z_2\ge z_3\ge0$. We now choose the perturbation using only the eigenvalues. One choice must work on every required edge of the deficit simplex at these eigenvalues. It is made before selecting an edge.

### S comparison

At a hit or miss $z_2+z_3\le1$. Set

$$
(\delta_1,\delta_2,\delta_3)=(0,t,-t),\qquad |t|\le\min(k z_3,z_1-z_2).
$$

At hits $z_2+z_3=1$ and $r_1$ is still at least $r_2,r_3$. Hence the sum of the two smallest new coordinates is one. At fixed $d_1$ the scalar score is convex in $d_2$ because the quadratic coefficient is $2(1-z_2-z_3)\ge0$. Test both edges 12 and 13. An edge label lists the only entries allowed to be nonzero.

### G comparison

Put $(p,q,w)=2z-(1,1,1)$. Use

$$
\delta_i=t(z_i-1/2),\qquad |t|\le1/20,\qquad |\delta_i|\le k z_i.
$$

The signed entries are multiplied by $1+t>0$. This preserves both the boundary and its exterior. For a hit or miss the signed quadratic form on trace-free matrices has a nonpositive direction. It also has a nonpositive diagonal direction. If some pair sum of signed entries is nonpositive take a coordinate difference. Otherwise the off-diagonal part is strictly positive and the diagonal restriction must have a nonpositive direction.

The corrected score is convex along that diagonal direction, since its second derivative is the negative of twice the rescaled signed form. Maximizing over the line segment in the simplex reduces the problem to edges 12, 13 and 23. A zero-size simplex is already covered.

If $q>0$, the trace-free diagonal restriction has determinant proportional to $pq+w(p+q)$, so $w\le-pq/(p+q)$. Indeed for larger $w$ the diagonal form in the first two coordinates has positive determinant and positive first pivot. This proves the domain restriction used below.

## 18. Exact verification on five cubes

### Parameterizations

Use coordinates $(a,v,c)$ in the unit cube. In T0 take $y=a/2$ and in T1 take $y=(1+a)/2$. Set

$$
z=(y+v/(1-v),y,c\min(y,1-y)).
$$

These charts cover the S domain. For G with $q\le0$ use G0, which is T0 with all three edges. Otherwise set $U=q/p$ and $V=pq/(p+q)$. They are in $(0,1]$ by §17 and $w\ge-1$. For $V\le U$ use $(U,V)=(a,av)$ in G1. For $U\le V$ use $(U,V)=(av,v)$ in G2. In either case set

$$
z=((1+V(1+U)/U)/2,(1+V(1+U))/2,c(1-V)/2).
$$

Cancel common factors first. Cleared polynomials extend to boundary faces. Within each box T1 permits $|t|$ up to the smaller of $k$ times the minimum third coordinate and the minimum $v$, because $z_1-z_2=v/(1-v)$. In G1 and G2 it suffices to check $|t||z_i-1/2|\le k z_i$ at the extreme coordinates. For both tests use $t=0$ if the box meets a zero coordinate. T0 and G0 always use zero.

### Upper bound for the logarithm

The logarithm in $-F_0$ has positive coefficient $2\gamma$. Keep $F_0'$ and $L_i$ exact. For $b_0=1/2$ in S and $5/6$ in G set $x=(z/h-b_0)/(1+b_0)$ and $\rho=b_0/(2+b_0)$. Use

$$
Q_4(x)=\sum_{j=0}^4\binom4j\binom{9-j}4 x^j.
$$

Take $N_5$ through degree five in the product of $Q_4$ with the Taylor polynomial of degree five for $\log(1+x)$. Both programs check positive coefficients for $Q_4(y-1)$ and

$$
(1+x)(N_5'Q_4-N_5Q_4')-Q_4^2=c_0 x^9,\qquad c_0>0.
$$

The rational function minus the logarithm therefore has minimum zero at zero on $x>-1$. An upper bound for $\log(1+z/h)$ is

$$
N_5(x)/Q_4(x)+2\sum_{j=0}^{19}\frac{\rho^{2j+1}}{2j+1}+\frac{2\rho^{41}}{41(1-\rho^2)}.
$$

## 18. Bernstein certificates

On each edge let the two nonzero deficits be $u\sum z_i$ and $(1-u)\sum z_i$. Replace the log as in §18 and subtract the resulting upper score from $C$. Multiply by the positive product of $(h+z_i)^2Q_4(x_i)$, then clear the chart denominator by $(1-v)^9$ in T0, T1 and G0 or $a^9$ in G2. No chart denominator remains in G1.

Each coordinate denominator before substitution has degree six. The terms in §17 add at most three degrees overall, so total degree is at most 21 and individual degree at most nine. Substitution gives the degree caps in the table. For example, in G1 the degree in $a$ is at most the total degree plus the degree in $z_2$, and in G2 the degree in $a$ is at most nine from clearing the first coordinate plus nine from the second.

| Chart | Degrees in a, v, c | Expansion boxes | Interpolation boxes |
| --- | ---: | ---: | ---: |
| T0 | 21, 9, 9 | 7 | 5 |
| T1 | 21, 9, 9 | 320 | 370 |
| G0 | 21, 9, 9 | 7 | 5 |
| G1 | 30, 21, 9 | 106 | 96 |
| G2 | 18, 30, 9 | 81 | 77 |

At each tensor Bernstein index retain the quadratic in $u$ written as $a_0(1-u)^2+2b_1u(1-u)+a_2u^2$. Positive endpoints and either $b_1\ge0$ or $b_1^2<a_0a_2$ prove strict positivity. The Bernstein basis is nonnegative and sums to one. The coefficients are affine in $t$, so tables for $t=-1/20,1/20$ suffice for all choices used. These endpoint tables are interpolation data. Admissibility is required for the actual $t$ chosen on the box.

Both programs require a single admissible $t$ to pass at every index on every required edge. A failed box is bisected and both halves must pass. The counts include only accepted terminal boxes. The expansion proof uses 521 boxes. The independent interpolation proof uses 553 boxes. Thus the bound on the score with the constants of §16 holds for all hits and misses. This step uses no restriction on their probabilities.

## 19. Scaling and transfer

### Theorem 12. Uniform continuation bounds

For the parameters of §16, $Y\ge c'_G X^{3/2}$ in every finite physical tree and $B\ge c'_S A^{3/2}$ in the model. Theorem 4 holds with $c'_S$ replacing $c_S$, including its extra-column case. Both unnormalized inequalities extend to limits of moment pairs.

**Proof.** The G covariance term in §16 is nonnegative for every trace-free increment. For S it is nonnegative whenever the increment kills a normal. Hence $\lambda B-A\ge-C$ in the respective classes. In the model apply this to the scaled matrices $P/s,H/s$ for arbitrary $s>0$. Then $\lambda B\ge s A-Cs^3$. Maximizing the right side proves $B\ge 2 A^{3/2}/(\lambda\sqrt{27C})$. For the physical G estimate set $A=X/\ell^2$, $B=Y/\ell^3$ and optimize in $\ell$.

### The physical S estimate

At an S hit the least eigenvalue $r$ of $R_0$ satisfies $0\le r\le1/2$, and the next eigenvalue is $1-r$. If $e$ is a least eigenvector then

$$
2R_0-I\succeq(1-2r)(I-2ee^\top).
$$

The absolute eigenvalues of a trace-free symmetric increment $F$ are $v+d,v,d$ with $v\ge d\ge0$. The trace against $F^2$ is therefore at least $-2vd$. This is the loss estimate of §8. Put $M=E\sum d^2$ over the prepared tree. We use the physical energy lemma of §8, which is independent of the chosen stopping test,

$$
M\le(11/3)\ell B,\qquad E\sum |F|^2=A.
$$

Using $2vd=d\sqrt{2|F|^2-3d^2}-d^2$ and Cauchy–Schwarz bounds the expected loss by $\sqrt{M(2A-3M)}-M$. Since $|F|^2\ge6d^2$, the ratio $M/A$ lies in $[0,1/6]$ for $A>0$. On this interval $g_0$ increases. Thus $M/A\le u$ as defined in Theorem 4, and

$$
\lambda Y\ge\ell X[1-g_0(u)]-C\ell^3.
$$

Maximizing in $\ell$ gives the finite-shift assertion. Along any sequence with bounded $R$ and $X$ tending to zero, $Y/X=R\sqrt X$ tends to zero. This proves the lower-limit claim. For $X=0$ the unnormalized bound follows from nonnegativity.

## 19. Numerical consequences and checks

### Example at a positive shift

To evaluate the physical S bound at fixed $X$, replace $Y/X$ by $R\sqrt X$ on its right side. The resulting right side is continuous and nonincreasing in $R$. It meets the strictly increasing left side exactly once. The G estimate remains available at every shift. The crossover is the value of $X$ where the root equals the matching G coefficient, $c_G$ for Version 3 and $c'_G$ for Theorem 12.

| Quantity | Version 3 | Theorem 12 |
| --- | ---: | ---: |
| Lower bound for R at $X=10^{-7}$ | 0.329867223576… | 0.329995749862… |
| Crossover X, rounded | 1.166855 × $10^{-7}$ | 1.193244 × $10^{-7}$ |

The old full scalar comparison has a ceiling in §9. The new proof changes the score by a term involving stationarity and changes the multiplier on cost. It therefore uses a different inequality. The improvement does not contradict that ceiling or determine the sharp physical infimum.

### Verification

The expansion program in the continuation directory constructs the polynomials by exact arithmetic. The audit program independently uses the original diagonal trace formula and rational interpolation at grid nodes $j/48$ in each chart variable. It uses the two vertices and midpoint of each edge, a different subdivision order and separately chosen admissible parameters. Both use integers with downward rounding in the Bernstein stage. The distribution explains all integer bounds.

The programs gains.py and transfer.py certify the local gaps and the finite-shift values. The script identities.py tests the matrix reduction in 36 rational noncommuting examples. The numerical solver matrix.py uses floating point and plays no role in the proof of Theorem 12.

Each trial in §§16–19 commutes with the prefix optimizer. The proof does not require $H$ or $Q$ to commute with it. The local optimizer of §15 has no such restriction.

## 20. Stopping earlier

### Theorem 13. Improved spectral variance bounds

Use the following exact parameters, with $s=1+k$ and $\lambda=s^2/(2s-1)$. Each row defines its own potential by §16.

| Test | h | K | b | γ |
| --- | ---: | ---: | ---: | ---: |
| G | 0.835849 | −0.97500756 | 0.33508076 | 3.478905 |
| S | 1.674442 | −2.0733084 | 0.457883 | 14.523175 |

These parameters give the following stopping scales and score bounds.

| Test | k | C | $c^*=2/(\lambda\sqrt{27C})$ |
| --- | ---: | ---: | ---: |
| G | 0.056841 | 1.34992 | 0.330320853055… |
| S | 0.103646 | 1.208735 | 0.347004654672… |

Every finite physical tree satisfies $Y\ge c_G^* X^{3/2}$. Every finite model tree satisfies $B\ge c_S^* A^{3/2}$. These inequalities pass to limits of the respective moment pairs. For physical trees with $X>0$,

$$
R\ge\max(c_G^*,c_S^*[1-g_0(u)]^{3/2}),\qquad u=\min(1/6,11Y/(3X)).
$$

Here $g_0$ is as in Theorem 4. Thus $\liminf R\ge c_S^*$ as $X$ decreases to zero. The extra column condition in Theorem 4 gives $R\ge c_S^*$ throughout its range.

### The new rule

**Proof.** The preparation and prefix argument of §§5–6 still apply. Evaluate the stopping functions of §6 at $sZ$ instead of $Z$. At the prepared root the optimizer is zero and both stopping functions are strictly negative. On a continuous path from the prepared root to the original surface for this profile, the scaled test reaches zero strictly earlier. Indeed at an original zero its value is $s-1>0$ for either test.

Write $\xi_i=sz_i$ in decreasing order. Use $W=R_0/\lambda$ in the suffix and take $R_0$ diagonal in the optimizer basis, with entries

$$
G:\quad r_i=\xi_i,\qquad S:\quad (r_1,r_2,r_3)=(\max(z_1,\xi_2),\xi_2,\xi_3).
$$

Apply this prescription at both hits and misses. For S the first entry is the smallest one in $[z_1,sz_1]$ that keeps it above the other two. At a tie of the two largest eigenvalues the prescription agrees on their eigenspace.

## 20. The score on the earlier surface

### The cost multiplier

Put $D=R_0-Z$. Every coordinate has $0\le\delta_i\le k z_i$. The numerator of the residual $G_0$ in §16 has diagonal entries

$$
(\lambda-1)(z_i^2+2z_i\delta_i)-\delta_i^2.
$$

This concave quadratic is nonnegative at zero and vanishes at $kz_i$ because $\lambda-1=k^2/(1+2k)$. The prefix cost is nonnegative. We obtain the inequality for $\lambda B-A$ in §16, with the new score $J_D$ and the new stopping rule. The choice at a miss costs nothing since $Q=0$ there.

### Singular optimizers

The calculation must now allow singular $Z$ even if $D$ is nonzero. Retain $M,T,U$ from §17. By §5 the kernel of $T$ is invariant under $U$ and hence under $Z$. Also $M$ annihilates that kernel. Choose an eigenbasis of $Z$ adapted to the orthogonal decomposition by this kernel.

If a unit eigenvector $e$ in the range of $T$ has positive $Z$ eigenvalue, then $Z-\epsilon ee^\top$ satisfies both inequalities for small $\epsilon>0$. Stationarity gives $e^\top M e=0$. Since $M\succeq0$, it kills $e$. Thus $M$ vanishes on the entire positive eigenspace of $Z$. This conclusion is independent of the adapted basis.

For $z_i=0$ we have $\delta_i=0$. Consequently $\delta_i M_{ii}=0$ for every $i$. Taking only the weighted diagonal equations gives the identity for $(QT)_{ii}$ wherever it is needed. No vanishing of $M$ on the kernel of $Z$ is required. The corrected score of §17 holds unchanged. At hits all pair sums of $r$ are at least one, so the off-diagonal contribution is nonpositive. At misses choose the simultaneous basis as in §17.

### Reduction to edges

The deficits satisfy $\sum_i d_i=\sum_i\xi_i/s$. For S we have $r_2+r_3=\xi_2+\xi_3\le1$. Convexity at fixed $d_1$ again leaves edges 12 and 13. For G the signed form has entries $2\xi_i-1$, so the diagonal-direction argument of §17 leaves all three edges. The trial is fixed before making either reduction.

## 20. Why the largest coordinate matters

### A necessary condition for uniform dilation

First consider using $r_i=sz_i$ in both tests. The scalar relaxation contains the ray $z=(t,1/(2s),1/(2s))$ for large $t$. Take $d=(u,1-u,0)\sum_i z_i$. The coefficient of $t^3$ in the diagonal score is

$$
-(1-b/3)+[3-b+2k(1-b)]u-2(1+k)u^2.
$$

Indeed the second coordinate has $1-2r_2=0$, and the remaining lower-coordinate terms grow at most linearly. At $b=1/3$ the maximum of this polynomial on $[0,1]$ is $2k^2/[9(1+k)]$, attained at $u=(2+k)/(3(1+k))$. Thus for every $k>0$ that choice of $b$ fails for the uniformly dilated scalar comparison. This obstruction concerns the relaxation only.

Reoptimizing $b$ gives certificates even under uniform dilation. The intermediate results below use the same multiplier and logarithm estimate as the final proof. Their parameters and expansion checks are in early.py.

| Test | k | C | Intermediate coefficient |
| --- | ---: | ---: | ---: |
| G | 0.056842 | 1.34994 | 0.330318374211… |
| S | 0.075 | 1.22426 | 0.346172205789… |

For S, setting $r_1=z_1$ whenever $z_1\ge\xi_2$ removes the extra terms in this leading coefficient. In the remaining region the choice $r_1=\xi_2$ preserves the required eigenvalue order. Retuning the potential with this rule gives the S row of Theorem 13. The G row uses uniform dilation throughout.

### The S charts

Use $(a,v,c)$ in the unit cube. Set $y=a/2$ in chart 0 and $y=(1+a)/2$ in chart 1. Write $w=c\min(y,1-y)$. The ordered triple $\xi=(x,y,w)$ is covered by

$$
N:\quad x=y(1+kv),\qquad F:\quad x=sy+v/(1-v).
$$

Use $r_1=y$ in N and $r_1=x/s$ in F. T denotes the ordered chart with edge 12. R exchanges the two lower coordinates and still uses edge 12, thus checking edge 13 of the ordered chart. In either representation $y$ remains the larger lower coordinate. The two formulas for $r_1$ agree at $x=sy$. When $y=0$, F covers all $x\ge0$.

## 20. Verification of the uniform comparison

### Polynomial to be tested

Use G0, G1 and G2 from §18 with $\xi$ in place of $z$. In every chart put $z_i=\xi_i/s$, choose the indicated pair $i,j$ and set $d_i=u\sum z_l$, $d_j=(1-u)\sum z_l$ and the remaining deficit to zero. Use the rational log upper bound of §18 in the undifferentiated term only. Denote the resulting diagonal score by $\bar J$. For $D_i=(h+z_i)^2Q_4((z_i/h-b_0)/(1+b_0))$ the test polynomial is

$$
l^9 D_1 D_2 D_3 (C-\bar J).
$$

Here $l=1-v$ for F and G0, $l=a$ for G2, and $l=1$ elsewhere. These factors are positive in the finite chart interiors. Polynomial extension treats the faces. In each summand the three denominator factors use degree six per coordinate. At most three more powers in total arise from the score, including deficits and the affine change in $r_1$. Hence the single chart denominator needs power at most nine.

For G1 the coordinate degrees in $a$ are $(1,2,1)$ and in $v$ are $(1,1,1)$. For G2 the $a$ denominator occurs only in the first coordinate. In a monomial with exponents $i,j,k$ the cleared degree in $a$ is at most $9+j\le18$, and the $v$ degree is at most $i+2j+k\le30$. The third chart variable occurs in just one coordinate, including after the R exchange. In N the replacement $r_1=y$ is linear in the lower coordinate and independent of $v$. In F only the first coordinate has denominator $1-v$. These observations give the degree bounds used in interpolation.

| Chart group | Degrees in a, v, c | Edges tested | Expansion | Interpolation |
| --- | ---: | ---: | ---: | ---: |
| T0N and T0F | 21, 9, 9 | 2 | 8 | 6 |
| T1N and T1F | 21, 9, 9 | 2 | 39 | 35 |
| R0N and R0F | 21, 9, 9 | 2 | 8 | 6 |
| R1N and R1F | 21, 9, 9 | 2 | 52 | 40 |
| G0 | 21, 9, 9 | 3 | 15 | 11 |
| G1 | 30, 21, 9 | 3 | 135 | 111 |
| G2 | 18, 30, 9 | 3 | 30 | 33 |
| Total | All | 17 | 287 | 242 |

The last two columns count accepted boxes. Subdivision can differ by edge because the trial is already fixed throughout each chart. Each test uses the quadratic Bernstein criterion in §18.

## 20. Independent check and transfer

### Two arithmetic implementations

The expansion proof forms coefficients with rational arithmetic and clears positive denominators. Each Bernstein table is then scaled by a common power of two and rounded down to integers. Subsequent midpoint averages are also rounded down. Nonnegative subdivision weights keep these entries below the exact ones. The final univariate Bernstein weights are nonnegative as well, so positivity of a lowered quadratic suffices.

The second program evaluates the original trace expression on a product grid with nodes $j/48$ for $j=1,\ldots,d+1$ on an axis of degree $d$. At each node it evaluates the two edge endpoints and midpoint. Specifically, for diagonal $H_i=z_i-d_i$ it computes

$$
\sum_i[H_i^2-H_i(2z_i H_i-z_i^2)+\phi(z_i)+\phi'(z_i)(H_i-z_i)]
$$

$$
\qquad +2\sum_i\delta_i d_i(\pi(z_i)+H_i),
$$

with the same log majorant. This is the diagonal expression of §17 because $\pi(z_i)+H_i=L_i-d_i$. Interpolation recovers the polynomial uniquely by the degree bounds. This implementation uses a different splitting order and exact integer subdivision up to a common positive factor. It imports no code from the expansion proof.

Both prove $J_D\le C$ over the full relaxation. At a G hit the covariance term is nonnegative. At an S hit $r_2+r_3=1$ and $0\le r_3\le1/2$. Thus both the model and physical estimates of §19 apply, including the estimate for the least absolute eigenvalue of each physical increment. Scaling the model and optimizing over $\ell$ in the physical estimates proves Theorem 13.

### Size of the improvement

| Quantity | Theorem 12 | Theorem 13 |
| --- | ---: | ---: |
| Physical G | 0.329391848547… | 0.330320853055… |
| Model and limiting S | 0.343970935529… | 0.347004654672… |
| Physical R bound at $X=10^{-7}$ | 0.329995749862… | 0.332846749846… |
| Crossover X | 1.193244 × $10^{-7}$ | 1.989162 × $10^{-7}$ |

The crossover is rounded. The transfer program brackets it and the unique root from §19 by outward rational square-root bounds. The new limiting S coefficient still lies below the construction in Theorem 1. No optimality of the profile family is assumed.

## 21. Noncommuting first hits

### Theorem 14. Attainable states with a strict local gap

For each of the S and G tests of §16 with the original stopping surface, and each of the two tests of §20 with its earlier surface, there are first hits at which every trial commuting with $Z$ is strictly suboptimal. The examples attain the visit probabilities of Theorem 6 as first-hit probabilities in the corresponding monotone classes, measured on the original paths as in §13. Both conclusions hold on relatively open pieces of the respective stopping surfaces, including states with no common invariant line for $P,H$.

For this section let $s=1$ in the original examples and $s=1+k$ in the earlier ones. The phrase original here refers to the surface in §16. The local objective is that of Theorem 9 for $s=1$. For $s>1$ we use the rescaled objective of §16 with the multiplier of Theorem 13.

### Construction of the four states

**Proof.** Start at $5I,0$ and physically take $f=1/2$, $\ell=1/30$. Use the following inputs for both surfaces.

| Test | x | y | a | c | u |
| --- | ---: | ---: | ---: | ---: | ---: |
| S | 0.98 | 0.55 | 0.10 | 0.50 | 0.20 |
| G | 0.95 | 0.75 | 0.40 | 0.60 | 0.30 |

For S take $w=1-y$. For G take $w=1/2-(x-1/2)(y-1/2)/(x+y-1)$. Set

$$
Z=\operatorname{diag}(x,y,w)/s,\qquad H=Z-T.
$$

The diagonal of $sT$ is $(a,c,x+y+w-a-c)$ and its only nonzero off-diagonal pair is $12,21$, with value $u$. Let $U=(hI+Z)^{-1}$. Find the unique symmetric solution of

$$
S_0T+TS_0=2\gamma UTU,\qquad P=S_0+KI-bZ,\qquad Q=P+H.
$$

Here $T\succ0$, so the linear system is invertible by diagonalizing $T$. The operator of §5 satisfies $\mathcal A(T)=0$. If its least eigenvalue were negative, the corresponding nonzero positive semidefinite eigenmatrix from §5 would be orthogonal to $T$, an impossibility. The sufficiency test there proves that $Z$ is exactly the optimizer. The prescribed $\xi=(x,y,w)$ lies on the required boundary.

## 21. The path and its probability

### A last coat in the third direction

Let $P_B$ denote the leading two-dimensional block of $P$. Direct rational checks in oblique.py and surface.py give

$$
Q\succ0,\quad 5I-P\succ0,\quad I-sH\succ0,\quad H_{33}<0,\quad \pi(0)<5,
$$

$$
P_B\succ\pi(1/s)I,\qquad P_{33}=\pi(w/s).
$$

All matrices have the displayed block decomposition at the four examples. First reach $H$ at $P=5I$ by the field transfers in §12. In the physical monotone class one may instead take its single split with no column restriction. Along the desired paths each increasing field eigenvalue is bounded by its final value, since the transfers at a scalar root use the target eigenbasis. The physical single split interpolates from zero. Thus the largest field eigenvalue stays below $1/s$. The optimizer is the positive part of the current field, since $P=5I$ and $\pi(0)<5$. A trace-free field has a nonpositive eigenvalue, so the sum of the two smallest scaled optimizer eigenvalues is strictly below one. Both stopping functions are negative.

Now coat the leading block down to $P_B$ at fixed $H$. Symmetry under third-axis reflection keeps the optimizer block diagonal. Its third entry is zero since $H_{33}<0$ and the third budget parameter is still 5. A hit would require both block eigenvalues of the current optimizer $Z_B$ to be at least $1/s$. In that event $T_B=Z_B-H_B\succ0$, and both optimizer constraints on the block are strict. Taking the trace of its stationarity equation gives, for the current block $P_B'$,

$$
\operatorname{tr}(P_B'T_B)=\operatorname{tr}(\pi(Z_B)T_B)\le\pi(1/s)\operatorname{tr}T_B.
$$

This contradicts $P_B'\succeq P_B\succ\pi(1/s)I$. Finally reduce the third entry of $P$ to its target. The leading optimizer block stays fixed. The scalar optimizer in the third coordinate is strictly below $w/s$ until the endpoint. This prevents an S hit in the S example. For G the trace-free diagonal test with reciprocal signed entries from §13 has strictly negative value up to the endpoint. Every sibling admits the completion in §11.

The path therefore realizes the desired first hit. The explicit coat order is what keeps earlier states outside the surface.

## 21. Stability of first-hit reachability

### Sharp probabilities

At the scalar root Theorem 6 bounds the probability of even visiting the state. The preceding constructions attain those probabilities on paths without any earlier contact. With $h_i$ the eigenvalues of the target field, the exact bounds are $\prod_{h_i>0}5/(5+h_i)$ for the monotone model and $5/(5+\max h_i)$ for physical monotone trees.

| Surface | Test | Monotone model | Physical monotone |
| --- | ---: | ---: | ---: |
| Original | S | 0.843057 | 0.843785 |
| Original | G | 0.875572 | 0.875572 |
| Earlier | S | 0.855678 | 0.856348 |
| Earlier | G | 0.881471 | 0.881471 |

Values are rounded. First contact refers to the designated path, including its interpolated segments. The estimates concern one specified state and its own tree.

### Perturbing the state

There is a neighborhood on the stopping surface with the same attainment property. The strict field bound during the transfer stage persists. For the coats use the columns of the lower triangular Cholesky factor of $5I-P$, in order, as the three rank-one decrements. At the examples the first two are in the leading plane and the last is along $e_3$. This order depends continuously on the target and keeps every intermediate budget positive. The preceding block proof applied to arbitrary leading-plane coats. On the compact part of this path away from its endpoint, strict negativity persists by continuity.

Near the endpoint both optimizer constraints are strict. The Hessian in $Z$ at the maximum is negative definite. In the remainder estimate of §5 one may retain the extra term $-(b/3)\operatorname{tr}(TF^2)$, strictly negative for $F\ne0$. The implicit function theorem now gives smooth dependence of the optimizer. The eigenvalues are simple. Use $\xi_2+\xi_3-1$ for S and $pq+w'(p+q)$ for G, with $(p,q,w')=2\xi-(1,1,1)$. Both are local defining functions, negative before the hit.

Increasing $P_{33}$ from its endpoint changes the third eigenvalue of $Z$ at rate $1/\pi'(w/s)<0$ and leaves the other two fixed at the examples. The derivative of each defining function in this reverse direction is strictly negative. By continuity the last segment remains strictly outside until it reaches a nearby boundary target. This proves stability, including for targets with small off-block entries.

## 21. A test that changes the eigenbasis

### Rotation and a lower bound for every commuting trial

Write $L=1$ for the original local problem and $L=\lambda$ from §20 for the earlier one. Put $D=LH$ and minimize $F(V)=\operatorname{tr}[Q(V-D)^2]$ subject to $V-I/2$ in the relevant cone. The local cost in §16 depends on $F(V)/L$. For $L=1$, rotate $Z$ through angle $\theta$ in the first two coordinates with first column $(\cos\theta,\sin\theta,0)$. The derivative of the gain at zero is

$$
-2(z_1-z_2)(QT+TQ)_{12}.
$$

It equals about $-0.07206547$ for S and $0.04239483$ for G. The rotation stays feasible. This already improves the frozen trial in the appropriate direction.

Since $Z$ is simple, every commuting trial is diagonal in this frame. Write $q_i=Q_{ii}$ and $b_i=(QD)_{ii}$. A dual normal $n$ forces $\sum n_i(V_{ii}-1/2)\ge0$. Subtract twice $\rho$ times this expression and minimize over arbitrary diagonal entries. For

$$
\rho=\frac{\sum_i n_i(1/2-b_i/q_i)}{\sum_i n_i^2/q_i}>0
$$

the resulting lower bound is

$$
F_{\rm diag}\ge \operatorname{tr}(QD^2)+\rho\sum_i n_i-\sum_i(b_i+\rho n_i)^2/q_i.
$$

Take $n=(0,1,1)$ for S. For G take $n=(t^2,1,(1+t)^2)$ with $t=0.8284$ originally and $t=0.791$ on the earlier surface. Its trace is $\sqrt2$ times its norm, as required by §15.

### Feasible trials

Each row gives the diagonal and the only nonzero off-diagonal pair $V_{12}=V_{21}$.

| Surface and test | $V_{11}$ | $V_{22}$ | $V_{33}$ | $V_{12}$ |
| --- | ---: | ---: | ---: | ---: |
| Original S | 0.905870 | 0.154580 | 0.875310 | −0.152783 |
| Original G | 1.583910 | 1.446427 | 0.079099 | 0.413832 |
| Earlier S | 0.864226 | 0.480091 | 0.525081 | −0.044859 |
| Earlier G | 1.187251 | 1.049179 | 0.205713 | 0.116425 |

## 21. Quantitative separation

### Certified advantages

For S the matrix $\operatorname{tr}(V-I/2)I-(V-I/2)$ is positive definite in both trials. For G the shifted trace is positive and its square exceeds the squared norm. The rational checks compare the dual lower bound to the cost of each trial. The two middle columns give rounded values before division by $L$. The last column is a strict lower bound after division.

| Surface and test | Diagonal lower | Trial cost | Advantage greater than |
| --- | ---: | ---: | ---: |
| Original S | 0.1507371001 | 0.1207038643 | 0.0300 |
| Original G | 0.7749477222 | 0.6856103280 | 0.0893 |
| Earlier S | 0.6304987320 | 0.6241374588 | 0.0063 |
| Earlier G | 0.9266355522 | 0.9067000921 | 0.0198 |

Strict feasibility and strict numerical gaps persist in a continuous local eigenbasis of $Z$. To see explicitly that the neighborhoods contain irreducible pairs, keep $Z$ fixed, perturb $H$ through trace-free matrices with all off-diagonal entries nonzero, and recompute $P$ by the displayed linear system. Its solution is continuous since $T$ stays positive definite. The optimizer proof still holds, so these states remain on the surface.

If $P,H$ had a common invariant line, the orthogonal reflection reversing this line would preserve both matrices. Uniqueness would force the same symmetry of $Z$. Its simple spectrum makes that line one of the three coordinate axes, excluded by the perturbed $H$. This proves Theorem 14.

### What this changes

Theorem 14 rules out restricting the local optimum to the eigenbasis of the prefix optimizer, even on states attained at maximal monotone probability. Theorem 13 uses commuting trials because they admit a uniform scalar comparison for arbitrary budgets. Subtracting the local advantages in this table from its global constants would require an additional estimate on the mass of such states and on the remaining score. The four examples alone supply no such estimate.

## 22. What arithmetic tensor geometry measures

### Three observations of a first hit

Consider three scalar observations of the same stopping field $H$. Give each observer a coordinate vector for every distinct value it sees. Put the observers at the vertices of an auxiliary unit equilateral triangle. For a finite law with atoms $H_a$ of masses $p_a>0$ and observations $y_{ia}$, form

$$
T_{\rm law}=\sum_{a=1}^r p_a e_{y_{1a}}\otimes e_{y_{2a}}\otimes e_{y_{3a}}.
$$

This placement measures the cost of sharing an index in a tensor representation [6]. The triangle has no physical length scale in the laminate. If each observer separates all $r$ atoms, local relabeling and division by $p_a$ at the first site give the shared diagonal

$$
D_r=\sum_{a=1}^r e_a\otimes e_a\otimes e_a.
$$

The maps are invertible. The same conclusion holds if the observation vectors consist of powers zero through $r-1$ of each observation. The three Vandermonde matrices are invertible by separation. For the following functional claims assume Theorem 1.1 of the unreviewed preprint [6]. On the unit triangle the geometric weight is $3/2$. Monotonicity in both directions under these invertible maps gives the exact functional value $(3/2)\log_2 r$ in either representation.

### Two attainable distributions

For the joint laws of §13, group identical fields before defining atoms. Rotate the entire tree, including its normals, by the orthogonal matrix with rows

$$
(-42,19,54)/71,\qquad (51,-18,46)/71,\qquad (26,66,-3)/71.
$$

Observe the three diagonal entries in this frame. Rotation preserves the first-hit property and both moments. The script atg.py checks separation with exact fractions, inverts the three evaluation maps by polynomial interpolation and checks every entry of the resulting diagonal.

| Law | Branches | Fields | Gap exceeds | Functional value |
| --- | ---: | ---: | ---: | ---: |
| S | 8 | 8 | 0.0454 | 4.5 |
| G | 12 | 10 | 0.0266 | 4.98289… |

The last column assumes [6] and uses binary logarithms. These laws have only two and three distinct spectra respectively. Their diagonal observations also encode orientation. The next result removes that dependence.

## 22. Arbitrarily many spectra at fixed moments

### Theorem 15. Rotation-invariant observations

For either stopping rule of Theorem 13 and every positive integer $m$, there is an elementary tree with the same physical lift parameters $f=1/2$, $\ell=1/30$ and the same moments

$$
A=3/32,\qquad B=15/32.
$$

Every path of positive selected mass reaches the stopping surface. The joint law of $\operatorname{tr}H^3,\operatorname{tr}H^5,\operatorname{tr}H^7$ at the hit is, after relabeling, $D_{4m}/(4m)$. This shared index grows at fixed moments with rotation-invariant observations. The functional claim assumes [6].

**Proof.** For $j=1,\ldots,m$ put $u_j=j/(40m)$ and form two positive numbers

$$
t_{j,\pm}=(1-u_j^2\pm2u_j)/(1+u_j^2).
$$

The plus values increase strictly above one and the minus values decrease strictly below one. All are between 0.9 and 1.1. Each pair has sum of squares two. Choose one of the $2m$ values uniformly and an independent fair sign. Put $x=\pm t/8$. The intended field is a permutation of $(x,x,-2x)$ on the diagonal.

Make these choices by binary mixing of copies of the identical root $5I,0$. Within each copy hold $P=5I$ fixed and split the field from zero to $(0,-x,x)$ and $(0,x,-x)$ with equal weights. In the first child use $(x,-2x,x)$ and $(-2x,x,x)$ with weights $2/3,1/3$. In the second child interchange the last two coordinates of this construction. Each split fixes a normal column of $H$. The budgets $Q=5I+H$ vary with the field and are positive definite. At every point until coating, $Z=H_+$ and its scaled norm as an operator is at most $11s/40<1/2$.

Exhaust each budget by coordinate coats. At the selected leaf $P=-H$. Both profiles satisfy $\pi(1/(2s))>11/40$. The scalar derivative formula in §13 makes every terminal optimizer coordinate strictly larger than $1/(2s)$. Thus each branch crosses the required surface while its field is constant. The moment contribution is unchanged by marking the crossing.

### Moments and observations

Every selected leaf has $|H|^2=6x^2$. Conditional on its fixed field, the coats cost $\operatorname{tr}[(5I+H)H^2]$. The cubic term averages to zero by sign symmetry. Since $E t^2=1$, the moments are $A=6/64$ and $B=5A$ as claimed. The physical quantities are $X=\ell^2 A$ and $Y=\ell^3 B$ in every example.

For odd $d=3,5,7$ the observation is $(2-2^d)x^d$, injective in $x$. Permutations disappear. All $4m$ values have equal probability, proving Theorem 15. The verification script replication.py checks finite instances through 800 atoms. The argument applies to every $m$.

## 22. The external results used here

### Scope and conventions

The construction above and its moment identities are independent of [6]. For the functional and wire estimates, assume Theorem 1.1 and Corollary 1.2 of that unreviewed preprint. No variance bound uses either result. The statements below are quoted verbatim from OpenAI, Arithmetic tensor geometry [6], pp. 2–3, with typography adapted.

Let $S$ be a finite, nonempty set in the Euclidean plane. Use a finite-dimensional complex space with a chosen basis at each site. Group all factors at a site before applying a local linear map there. Such maps, one per site, define a restriction. Logarithms have base two. For each nonempty $I\subseteq S$, write $\Delta(I)$ for half the perimeter of its convex hull, taking the length for a segment and zero for a singleton. In standard bases put

$$
D_I(d)=\sum_{j=1}^{d}\bigotimes_{x\in I}e_j,\qquad d\ge1,
$$

with $d$ integral and unit factors outside $I$. A wire has two sites. For a product $Y$ of independent shared indices its weight is

$$
Y=\bigotimes_{\nu}D_{I_\nu}(d_\nu),\qquad w(Y)=\sum_{\nu}\Delta(I_\nu)\log_2 d_\nu.
$$

### Quotation from [6]   ·   Theorem 1.1

**Theorem 1.1** (Planar spectral functionals and the two-error bound). There exist compatible ordinary spectral functionals $H$ on complex tensors at nonempty finite sets $S$ of points in the Euclidean plane, with

$$
H(D_I(d))=\Delta(I)\log d\qquad(\emptyset\ne I\subseteq S).
$$

For $\Delta(S)>0$, the functional on $S$ has the form $\Delta(S)\log\varphi_S$. The nonnegative function $\varphi_S$ equals one on nonzero simple tensors and zero on the zero tensor. It is monotone under tensor restrictions and multiplicative under tensor products. It is additive on direct sums in which each point uses separate blocks. Adjoining or deleting trivial factors preserves $H$. Thus, for $I\subseteq S$ of positive diameter and $V$ on $I$,

$$
\varphi_S(V\otimes\mathbf1_{S\setminus I})=\varphi_I(V)^{\Delta(I)/\Delta(S)}.
$$

Write $\mathcal P=\mathcal P_2$ for the pointwise supremum of $H$ over all such complex systems on the whole plane.

## 22. The two-error inequality and its limit

### Quotation from [6]   ·   Theorem 1.1, continued

Let $Y$ be a product of shared indices on nonempty subsets of $S$. By multiplicativity before taking logarithms, every such $H$ has the same value $H(Y)=w(Y)$ at the given points. A decomposition $Y=Z+G+L$ with $Z\in2^{-b}\mathbb Z$ and $G\in2^q\mathbb Z$ entrywise, for integers $b\ge0$ and $q\ge1$, obeys the estimate

$$
(1.1)\qquad (1-\alpha-\beta)(\mathcal P(Y)-\mathcal P(Z))\le(\alpha+\beta)\operatorname{diam}(S)\log D_Y+\Delta(S)\log 3,
$$

whenever $\alpha+\beta<1$. Here $D_Y$ counts all entries of $Y$, including zeros, $\alpha=\log(1+3\|L\|_F/\|Y\|_F)$, and $\beta=b/(b+q)$. In particular $L=Y-Z-G$ has entries in $2^{-b}\mathbb Z$.

### Quotation from [6]   ·   Corollary 1.2

**Corollary 1.2** (Lower bound per copy). For a fixed product $Y$ of shared indices, suppose $Y^{\otimes n}=Z_n+G_n+L_n$ as in Theorem 1.1, with $b_n/q_n\to0$ and $\|L_n\|_F/\|Y\|_F^n\to0$. Then $\liminf_n\mathcal P(Z_n)/n\ge w(Y)$. If $Z_n$ is a sum of $2^{o(n)}$ tensor restrictions of products of wires on $S$, the largest weighted wire length among the products is at least $nw(Y)-o(n)$.

### Application to the unit triangle

This ends the quotations. The diameter in the first term of (1.1) is one. The half-perimeter in the second term is $3/2$. The norm error is measured relative to the target and there is no norm bound on the congruence error $G$. The supremum uses all compatible systems at the given placement. Agreement on the approximation is unnecessary.

### Source of the two statements

OpenAI, Arithmetic tensor geometry, dated 9 December 2026, pp. 2–3. The excerpts retain the source terms. The following commit in openai/math and SHA-256 digest identify the PDF in [6].

a2bbc6fd79ca59f967fa6599169d1e688ca75185

532b755b3da3966c6bcca40d8fc0ecbace19c87170c0ee0eb41456185f763a68

## 22. Conditional wire-length bound

### Application of [6] to Theorem 15

Write $r=4m$ and $T=D_r/r$ in the relabeled bases. Suppose $T^{\otimes n}=Z_n+G_n+L_n$, where $Z_n$ has entries in $2^{-b}\mathbb Z$, $G_n$ has entries in $2^q\mathbb Z$, and $b\ge0$, $q\ge1$ are integers. Write $e=|L_n|/|T^{\otimes n}|$ in Frobenius norm. Suppose $Z_n$ is a sum of $M$ restrictions of products of pairwise wires on the three sites. A restriction applies a separate linear map at each site. Let $W$ be the largest sum of binary logarithms of wire dimensions in a product.

Set $\eta=\log_2(1+3e)+b/(b+q)<1$. Then Theorem 1.1 of [6] implies

$$
W\ge\frac32 n\log_2 r-\frac32\log_2 M-\frac{3n\eta\log_2 r+(3/2)\log_2 3}{1-\eta}.
$$

Indeed multiply the decomposition by $r^n$. The factor is integral, preserves the arithmetic conditions and leaves relative error unchanged. The target now has $r^{3n}$ entries. Local relabeling turns $D_r^{\otimes n}$ into a single shared index of size $r^n$. Thus $\mathcal P(D_r^{\otimes n})=(3/2)n\log_2 r$ under [6].

### Why the number of summands matters

Absorb the factor $r^n$ into one local output map in each summand. A product of wires of weight at most $W$ has $\varphi_S$ at most $2^{2W/3}$. Restriction preserves this upper bound. In the direct sum, take disjoint blocks at every site. Additivity bounds $\varphi_S$ by $M 2^{2W/3}$. The map that adds the blocks at each site restricts this tensor to the desired sum. Hence, for all systems simultaneously,

$$
\mathcal P(r^n Z_n)\le W+(3/2)\log_2 M.
$$

Apply inequality (1.1) of [6] with diameter one, half-perimeter $3/2$, $\alpha+\beta=\eta$ and $\log_2 D_Y=3n\log_2 r$. Dividing by $1-\eta>0$ gives the displayed bound. The arithmetic conditions here apply in the original indicator bases after relabeling. A general change of basis need not preserve them.

## 22. Consequences and limits of the tensor bound

### A finite example conditional on [6]

Take $m=2$, so each observer distinguishes eight equally likely values. Consider 100 independent copies of the observation tensor. Suppose $M\le16$, $b=1$, $q=99$ and $e\le0.001$. Then $\eta<0.015$, since $(1003/1000)^{200}<2$. The estimate above gives

$$
W>450-6-\frac{13.5+2.4}{0.985}>427.
$$

Here $\log_2 3<1.6$ follows by raising to the fifth power. Thus at least one summand requires more than 427 units of weighted wire length under these hypotheses. The total across all summands can be larger.

With $m$ fixed, $\log_2 M=o(n)$, $b/q$ tending to zero and $e$ tending to zero, Corollary 1.2 of [6] gives

$$
W\ge(3/2)n\log_2(4m)-o(n).
$$

For the two nonuniform distributions at the start of §22 this error statement applies to the normalized diagonal. Inverting the original probabilities separately on each copy can amplify errors and change denominators. The uniform distribution of Theorem 15 avoids that issue.

### Implications for the variance problem

Under [6], the functional grows without bound at the same $A,B$ and root parameters. Consequently no finite function of those two moments alone can bound this representation cost over all elementary trees. In particular, an increasing lower estimate for $B$ at fixed $A=3/32$ that diverges with this cost cannot hold in the full class. The examples leave open estimates with additional restrictions on the law.

The tensor result constrains a representation of a joint distribution. The spectral estimate of Theorem 13 comes from the stopping comparison. A proof connecting the two would need an independent restriction on the available wire representations or on the stopping laws near equality. The common state at a split does not impose such a restriction by itself.

Theorem 5 characterizes individual visits. Theorems 7, 8 and 14 give families of first hits with explicit paths. A general criterion for prescribed joint first-hit laws under a cost constraint remains open.

## 23. Conclusions and open questions

### Where the gain comes from

Theorem 13 improves the coefficient in two steps. The comparison stops when the scaled optimizer first reaches the surface. The new trial then changes the optimizer by a one-sided perturbation. The cost of this change is controlled by the multiplier $1+k^2/(1+2k)$. In the S test the largest eigenvalue can remain unchanged when it already dominates the two rescaled entries. This extra freedom matters on the unbounded part of the scalar domain.

The resulting bound holds uniformly over finite physical trees. At $X=10^{-7}$ the transfer improves the lower bound on $R$ from 0.329995749862 to 0.332846749846. As $X$ tends to zero the limiting lower bound still falls short of the construction in Theorem 1. Finding the sharp coefficient remains open.

### What a local improvement can establish

Theorem 5 decides whether an individual state can occur. Under monotonicity Theorem 6 also determines its largest visit probability. For the four examples in Theorem 14 this probability is attainable at a first hit. Each example admits a change of eigenbasis that beats the whole commuting class.

To turn these local gains into a larger uniform coefficient, one must control their average over the relevant stopping laws. A strict gain at an attainable state gives no lower bound on how often a nearly extremal tree visits that state. The prefix estimate of §14 also requires averaging. Applying it separately on successful paths can give a false inequality.

### A question about joint laws

Fix the starting state, the stopping rule and a budget for the expected cost. Which probability measures on the stopping surface can occur as first-hit laws, allowing for the mass of paths that miss the surface? A useful first case would be a law supported on a prescribed finite set of near-extremal states, with the continuation cost retained at each atom.

Theorem 15 gives laws with unbounded support size at fixed moments. The wire-length implication is conditional on [6]. Even rotation-invariant observations can recover an arbitrarily large shared index at fixed moments. A sharper comparison would need information about the paths to the atoms or their costs.

## 24. Evidence, scope and references

### What was checked

The archive contains the baseline, continuation and final calculations in the directories classic, continuation and research. Two implementations certify all 17 cases of §20 by expansion and interpolation. The comparison in review matches all 186,990 coefficients before rounding. A third calculation in review/additional-check uses a different logarithm bound. All three rely on the analytic reduction.

Appendix A identifies the programs and counts. Appendix B records the rerun of [4] for Theorems 1 and 2, including both exit sums and the angular checks. The analytic construction arguments still rely on [4]. Only the functional and wire claims in §22 require [6]. No formal proof assistant was used.

### Authorship and version history

Dylan Taylor directed the research. Version 2 describes earlier assistance from ChatGPT, Codex, Claude, Gemini and Grok. ChatGPT and Codex contributed substantially to the derivations, optimization, writing and verification code in Version 4. A separate AI agent examined Theorem 13 and the scalar verification programs. Codex assisted with the revision and reruns. This is a preprint.

Version 4.1 revises Version 4 of 31 December 2026 without changing the bounds. Version 3 was intermediate. The earlier versions are [4] and the anonymous AIRR record ARR-2026-2QKMHWYAZA9Q0SQG. Original text is CC BY 4.0. Prior CC0 material retains that status.

### References

[1] K. Golden and G. Papanicolaou (1983). Bounds for effective parameters of heterogeneous media by analytic continuation. Communications in Mathematical Physics 90, 473–491.

[2] G. W. Milton (2002). The Theory of Composites. Cambridge University Press, Chapters 9 and 18.

[3] G. W. Milton (2021). Some open problems in the theory of composites. Philosophical Transactions of the Royal Society A 379, 20200115.

[4] D. Taylor (2026). Spectral variance in three-dimensional hierarchical laminates. Version 2, 23 December. Manuscript, construction details and Supplements A–C. GitHub, DTaylor2027/spectral-variance-laminates. [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/spectral-variance-v2-dylan-taylor.md)

[5] D. Taylor (2026). Comparison supplement to Version 2. Same repository, comparison.md. Earlier estimates and the physical transfer argument. [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/comparison.md)

[6] OpenAI (2026). Arithmetic tensor geometry. Unreviewed preprint, 9 December. Theorem 1.1 and Corollary 1.2, pp. 2–3. [Source](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf)

## A. Certificate inventory

### A.1   Counting the polynomial tables

Each row counts the scalar entries of one implementation before any subdivision, including zeros. For each of the two implementations the final columns count accepted terminal boxes, excluding internal nodes and unsuccessful trials. The counts are for the polynomial step alone. Theorem 3 uses the G rows of §7 and Theorem 4 uses its S rows. Theorems 12 and 13 each use both profiles.

| Theorem | Charts | Edges tested | Entries | Expansion | Interpolation |
| --- | ---: | ---: | ---: | ---: | ---: |
| 13 | 11 | 17 | 186,990 | 287 | 242 |
| 12 | 5 | 13 | 222,920 | 521 | 553 |
| 3 | 3 | 9 | 186,615 | 312 | 314 |
| 4 | 4 | 4 | 36,300 | 218 | 218 |
| Total | 23 | 43 | 632,825 | 1,338 | 1,327 |

For Theorems 13, 3 and 4 the three numbers describing a quadratic are stored at each tensor index of each edge. If the chart degrees are $a,v,c$, put $N(a,v,c)=(a+1)(v+1)(c+1)$. For §§18 and 20 write

$$
U=N(21,9,9),\qquad V=N(30,21,9),\qquad W=N(18,30,9).
$$

In §20 the eight S tests and three G0 tests all have $U$ indices. The G1 and G2 charts have three edges each. Thus the count is $3(11U+3V+3W)$. The two implementations agree entry by entry before rounding on all 17 tables.

In §18 each box is tested jointly across the edges. Three vertex coefficients are shared by the edge quadratics. Each T chart has two middle coefficients and each G chart has three. The two values of $t$ double the count. Thus the five charts contribute $2(5+5)U+2(3+3)(U+V+W)$. Counting vertices separately on each edge would overcount the stored entries.

For §7 put $U'=N(24,10,10)$, $V'=N(34,24,10)$ and $W'=N(20,34,10)$. The counts are $9(U'+V'+W')$ for G and $12U'$ for S. Agreement of dimensions does not assert coefficient equality between the two methods in §§7 and 18.

A separate §20 calculation uses another logarithm bound and power coefficients in the edge variable. Its 17 tables contain $3(11N(27,11,11)+3N(38,27,11)+3N(22,38,11))=347868$ entries with 220 accepted boxes. These totals are excluded from the table.

## A. Certificate programs and checksums

### A.2   Primary programs

Paths start at the root of DTaylor2027/spectral-variance-laminates. All programs on this page are pinned to the following Version 4 commit. Each SHA-256 digest covers the raw bytes of the file named above it.

35110387727e822bb618028888ced1472888b507

### Theorem 13   ·   §20

**v4/research/verify.py** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/research/verify.py)

5398c71d6e178ca64b88342b628fecb0ca682cd47be293deb356013c24d5c0f0

**v4/research/audit.py** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/research/audit.py)

f5eeded60123ae13ecee9d034ccd100ce46abc0710f9dec0ef0c6932d76a1e6a

### Theorem 12   ·   §18

**v4/continuation/verify.py** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/continuation/verify.py)

ed766c0397fe807c2be3ce80524f8cd690688732848d05bd0a0b9f1911a2aa69

**v4/continuation/audit.py** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/continuation/audit.py)

15b76025110ff0d394bcc2425a20b11c78cbfdccb06e69c48d7b2b9ad20077ca

### Theorems 3 and 4   ·   §7

**v4/classic/verify.py** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/classic/verify.py)

8a15a0d8c894b99d483fa58f22bd07cfd941756cf5567d99567ab0151220e2d9

**v4/classic/audit.py** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/classic/audit.py)

12f27cd27f5e517984ec95ae9a95465eaf664da90d1fea3ead85db7fd497dad4

In each pair, verify.py expands the polynomial and audit.py interpolates it. Run each from its own directory with Python 3.12, assertions enabled. For the interpolation in §18 install NumPy as specified in v4/requirements.txt. The corresponding .log files record the subdivision totals used in A.1.

## A. Additional checks and replication

### A.3   Cross-checks for Theorem 13

The following paths use the same Version 4 commit as A.2. The comparison reconstructs all coefficients before rounding. The second program uses a different polynomial majorant. The third verifies the transfer to physical variables.

**v4/review/compare.py** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/review/compare.py)

404349b1b941af77d0f2b65d83d0c61be31bf24001958bab62bc89c2ac8ccfa0

**v4/review/additional-check/orthant.py** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/review/additional-check/orthant.py)

50cf0cb70eec03c86e2d44d91655d1871bd785389206826c4251a459d4990571

**v4/research/transfer.py** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/research/transfer.py)

480f547d820d71c1113fa4aeb5a3cea31162ab00c82b1e28009dba1b8642fb6c

### Replay and integrity

**v4/run_checks.py** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/run_checks.py)

96c51876292e81493d619ad6888fbe8b1e5b932d6fc43a2d77aabc3b70dae3b3

**v4/SHA256SUMS** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/35110387727e822bb618028888ced1472888b507/v4/SHA256SUMS)

cdfbcb951863d6a46dc3e912e16f74568e28f51af501ce8e8e49fde6a0a93a41

The last file fixes the complete set of 85 inputs, programs, outputs and manuscript files checked by the Version 4 runner. It covers the corresponding transfer checks in classic and continuation as well as the independent numerical tests. The Version 4.1 reproduction archive includes that unchanged directory and the construction archive from [4].

From the extracted release directory, run python3 -B verify_revision.py to verify both archives and reconstruct A.1 from the recorded table dimensions and leaf counts. To regenerate the computations, install the packages in requirements.txt and run python3 -B verify_revision.py --all. The runner uses temporary directories. Version 4.1 was tested with Python 3.12.16, NumPy 2.3.5, SymPy 1.14.0 and mpmath 1.3.0.

The full replay passed the construction suite and all 31 Version 4 programs. Timings are excluded from output comparisons. The numerical matrix diagnostic uses its internal assertions. This replay checks the polynomial computations subject to the domain reductions, degree bounds and sign arguments in the text.

## B. The earlier constructions

### B.1   Pinned sources for Theorems 1 and 2

References [4] and [5] use the same repository as Appendix A. The following commit identifies the Version 2 text and comparison supplement. The digest beneath each filename is its SHA-256.

0473a624e01a7212847c573628212e6ff76af7fb

**spectral-variance-v2-dylan-taylor.pdf** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/spectral-variance-v2-dylan-taylor.pdf)

3a61eb3af6ac8c61c2665178536a4d4214207f20078184993d0c07358a6b7bbe

**spectral-variance-v2-dylan-taylor.md** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/spectral-variance-v2-dylan-taylor.md)

ed5947617c5c4e60da26be9f04af3a5d58fba995816599df01bd2fa94a4045ad

**comparison.md** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/blob/0473a624e01a7212847c573628212e6ff76af7fb/comparison.md)

6d23172dcf37f700ef591a1821b9d3ffc8b2ef3f1383ce02f7b9752d46db5923

### Construction data

The replication archive is a separate asset of the GitHub release tagged v2. Its bytes are fixed by the digest below, independently of the Git commit. Its top-level directory is spectral-variance-v2-replication. Paths here and in B.2 are relative to that directory.

**spectral-variance-v2-replication.tar.gz** [Source](https://github.com/DTaylor2027/spectral-variance-laminates/releases/download/v2/spectral-variance-v2-replication.tar.gz)

151638619f3ccd23be7811dafb3d3489333854c7dc6acb5b097ec769d1d9f824

**SHA256SUMS.txt**

0c43fc2cf731c4645805f9a08aaf63305bd5c06a988f232eb11fe13853d4382b

**construction/run.py**

e15d0db4e0bed09c84421466e5b1b4282b624aea0901e91385365ff57ca99935

All 41 entries in the internal manifest passed. The Version 4.1 replay runs the construction suite of [4]. It does not rerun the unrelated earlier lower-bound programs in that release. The construction log and a copy of the pinned archive accompany this revision.

## B. Checks on the exit tables and angular limit

### B.2   Theorem 1   ·   Two successive oblique splits

**construction/two_stage/candidates.txt**

ba08c841a4d48faf177ab3bb84d9bb400865382bdf8edf962e3d992c002b123d

**construction/two_stage/check.py**

74aa97c63f36062ef1292f6c639089922dcfeb6a4c3d34f1925fb67ca323cfc3

**construction/two_stage/audit.py**

d5742220a1a0b6cbb49695af473e6610e771b74b7f8fb587c82a61d8a368e934

Both checks read the same 49 parameter rows. With $n=10000$ and $M=20000$ they covered 9,999 exit classes, of which 4,899 have oblique replacements. The first recovered the §4 intervals at scale $10^{32}$. The split-variance calculation produced tighter enclosures at scale $10^{34}$. The total mass is one and the strict ratio enclosure is

$$
0.3848490693458982<R<0.3848490693458983.
$$

### Theorem 2   ·   Nearly axial normals

**construction/near_frame.py**

5134f16ed26b27dcf2ef889c3334258965ebadad2c1ce3c006aefdae9e1388ea

**construction/angle_range.py**

094d3d7867c8b01d9714e89cf31c45475de9959764cc97042d9976010c8d31dd

**construction/near_finite.py**

28633baad03ffa358944d96b7b1789c1a544a447a178669b5fee7c7541f9da96

The first two programs check the cubic gain on $[1/5,23/100]$ and the leading change in $A$. For slope $1/125$ the finite test covered 30,001 modified exits and 60,002 branches. It bounded the angle by 0.46 degrees and gave

$$
B-A+1\le-42479399/982401000000000000.
$$

The finite test proves a particular case. The passage to arbitrary positive angular tolerance uses the uniform expansion and mesh estimate of [4, §5]. Both constructions retain the analytic realization and scaling arguments of [4].
