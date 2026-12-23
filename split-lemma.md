# The split inequality under a moving matrix constraint

**Dylan Taylor · Version 2 · Standalone proof of equation (7)**

Let $P,H$ be real symmetric matrices, $K$ real, $b,h>0$ and $\gamma\ge0$. Use the Frobenius inner product. Define

$$
 \phi(z)=-Kz^2+\tfrac b3z^3+2\gamma\{\log(1+z/h)-z/h\},
$$

$$
 F(P,H,Z)=\operatorname{tr}\left[P(ZH+HZ-Z^2)+\phi(Z)+\phi'(Z)(H-Z)\right],
 \qquad \Psi(P,H)=\max_{Z\succeq0,\ Z\succeq H} F(P,H,Z).
$$

Functions of symmetric matrices are defined by functional calculus. For a unit vector $n$ write $N=nn^\top$.

**Lemma.** The inequality $\Psi(P,H)\le C+E_c\Psi(P',H')$ holds in each of the following settings.

- In the finite model $P'=P+\xi N$, $E_c\xi=-d\le0$, $E_cH'=H$ and $(H'-H)n=0$ on both children. The cost is $C=d|Hn|^2$.
- On a physical split take raw positive shares $s_i$ summing to one and a scale $\ell>0$. The data $p,J,P$ are raw means of $p_i,J_i,P_i$, $p_i\ge0$, $p>0$, and $P_i+p_iN/\ell=P+pN/\ell$. Put $J=pH$, $J_i=p_iH_i$ when $p_i>0$, and $J_i=0$ otherwise. Here $E_c$ uses shares $s_i p_i/p$ on the positive-mass children and $C=(\sum_i s_i|J_i n|^2-|Jn|^2)/(p\ell)$.

The proof only needs binary chords, and a deterministic model drift is allowed. No differentiability of the optimizing matrix is assumed.

## 1. A restricted second variation

The leading term in $F$ at infinity in the positive cone is $-(2b/3)\operatorname{tr}Z^3$. This gives locally uniform boundedness of maximizers and attainment. The value is continuous by compactness for the upper limit and by adding $\|H'-H\|_{\rm op}I$ to a feasible test for the lower limit.

Fix any maximizer $Z$. Write $T=Z-H$, $R=(hI+Z)^{-1}$, $S=P-KI+bZ$ and

$$
 \mathcal A(U)=SU+US-2\gamma RUR,\qquad M=\mathcal A(T).
$$

Differentiating the traced polynomial and the log term gives $\nabla_Z F=-M$. For the log term use the derivative of $\operatorname{tr}\log(hI+Z)$ and $DR[U]=-RUR$. Every positive semidefinite direction is feasible to the right. Hence $M\succeq0$.

Let $\Pi$ be the orthogonal projector onto $\ker T$. Then $\Pi M\Pi=-2\gamma\Pi RTR\Pi$. Positivity forces $\Pi M\Pi=0$, so $M\Pi=0$. If $\gamma>0$, also $TR\Pi=0$. The equation for $M$ gives $TS\Pi=0$ in both cases. Hence $S$ and, when its term is present, $R$ preserve the kernel and its orthogonal complement.

For any $U=\Pi U\Pi\succeq0$, $Z+sU$ is feasible for $s\ge0$ and the first derivative vanishes. The second derivative at zero is $-\langle U,\mathcal A(U)\rangle$. To see this, differentiate $-\mathcal A(T)$ in direction $U$. Terms containing the derivative of $S$ vanish after pairing with $U$ since $TU=0$. Terms containing the derivative of $R$ vanish since $TRU=0$ when $\gamma>0$. Thus

$$
 \langle U,\mathcal A(U)\rangle\ge0
 \qquad (U=\Pi U\Pi\succeq0).
$$

This restricted second variation is enough for the split inequality. The separate uniqueness argument in §6, used in the stopping reduction, still needs its own justification of the stronger operator statement.

## 2. Feasible tests for the two directions

At an interior chord point parameterize each direction separately by $s\ge0$. In the selected direction put $D=\Pi\dot H\Pi$ and $U=D_+$, with $D=D_+-D_-$ and $D_\pm\succeq0$ of orthogonal supports. For the reverse direction recompute $D$ and $U$.

Take $Z_s=Z+sU+c_0s^2\Pi$. It is positive semidefinite. In the decomposition by $\ker T$ and its complement, the kernel block of $Z_s-H(s)$ is $sD_-+c_0s^2\Pi+O(s^2)$, the cross term is $O(s)$ and the complementary block stays positive definite. The Schur complement is positive semidefinite for large enough local $c_0$ and sufficiently small $s$. For a full kernel only the first block is needed. For a zero kernel the original test remains feasible. The physical chord $H(s)=J(s)/p(s)$ is smooth near every positive-mass interior point.

Compare $F(P(s),H(s),Z_s)$ with $F(P(s),H(s),Z)$ at the **same displaced state**. The linear variation in $Z$ and the term in $c_0$ vanish because $M\Pi=0$. The derivative of the test gradient at fixed $Z$ along the state is $\mathcal A(\dot H)-\dot PT-T\dot P$. When paired with $U$ the last two terms vanish and the first compresses to $\mathcal A(D)$. The difference is therefore

$$
 s^2\left(\langle U,\mathcal A(D)\rangle-\tfrac12\langle U,\mathcal A(U)\rangle\right)+o(s^2).
$$

Its coefficient equals

$$
 \tfrac12\langle U,\mathcal A(U)\rangle+2\gamma\operatorname{tr}(URD_-R)\ge0
$$

by the restricted second variation, $UD_-=0$ and positivity of the trace product. Curvature of $H(s)$ enters the kernel feasibility estimate at order two. In the objective difference, its contribution to the test gradient is multiplied by the $O(s)$ test displacement, giving order three.

## 3. From the pointwise correction to a chord

For the physical chord use $G=|Jn|^2+\ell p\Psi(P,H)$. At fixed $Z$ the expression is $|(J-pZ)n|^2$ plus a function affine in the raw chord parameter, by substituting the constant $P+pN/\ell$. It is convex. At a zero-mass endpoint the scaled value and all fixed tests extend by zero, since $J$ vanishes there and $H$ is constant on the positive portion of that chord. The preceding quadratic correction is multiplied by $\ell p>0$ at the interior point.

For the model first move along $P-tN$ for $0\le t\le d$ at fixed $H$. For a fixed feasible test the derivative of $F+t|Hn|^2$ is $|(H-Z)n|^2\ge0$. The constraint stays fixed, so the maximized value plus cost is nondecreasing. The remaining centered chord has fixed $Hn$. Its fixed-test expression is affine by direct substitution. Use $G=\Psi$ on this chord.

For either chord the sum of the two directional comparisons at any interior point $t$ gives

$$
 G(t+s)+G(t-s)-2G(t)\ge -o(s^2).
$$

Indeed both use the same original maximizer at $t$ and the fixed-test expression is convex on the chord. If $G$ exceeds its endpoint chord on $[\alpha,\beta]$, subtract that chord and add $\epsilon(t-\alpha)(t-\beta)$. For small $\epsilon>0$ the result still has a positive interior maximum, but at this maximum its centered second difference is at least $2\epsilon s^2-o(s^2)>0$, a contradiction. This proves the desired chord inequality. In the physical case subtract $|Jn|^2$ and divide by $\ell p$ to recover the selected shares and the variance cost. In the model combine the chord with the preceding drift. This proves the lemma.

**Scope.** This argument establishes the local step given the stated split data. It does not by itself prove uniqueness of the optimizer, the stopping construction, the global chart reduction or the final physical theorem.

This note is part of Version 2. The authorship disclosure and license in the main paper apply.
