# Spectral variance in three-dimensional hierarchical laminates

**Dylan Taylor**  
Independent Researcher · Denver, Colorado, USA  
[ORCID 0009-0002-2407-2482](https://orcid.org/0009-0002-2407-2482)

*Version 2 · 23 December 2026*

**Abstract.** How little spectral variance can a two-phase hierarchical laminate have when its spectral mean is prescribed? In three dimensions we give a strict improvement on the limiting coefficient of a fixed-frame staircase. The improvement holds on the same prescribed interval $0<\delta\le(1-f)/12$ under every positive angular tolerance about a fixed frame, where $f$ is the selected phase fraction and $\delta$ the shift of the spectral mean. In the other direction a matrix potential gives a universal coefficient $\sqrt{40/369}$ and a stronger limiting coefficient $\sqrt{500000/4229361}$. The two bounds use different stopping conditions. The first controls every trace-free increment. The second exploits the smaller set of increments in a finite model, with a quantified error for physical trees. Exact rational computations certify the finite example and the scalar inequalities in both lower bounds.

## Results

Let $f$ be the selected volume fraction, $0<f<1$, and let $g=1-f$. For the probability measure defined from the effective conductivity in §1 write $q$ for its mean and $V$ for its variance. We use

$$
 \delta=q-g/3,\qquad X=g\delta,\qquad Y=g(V+\delta^2).
$$

At $X>0$ the ratio of interest is $R=Y/X^{3/2}$. Thus $R\ge c$ means $V\ge c\sqrt g\,\delta^{3/2}-\delta^2$. The question is how small $R$ can be in dimension three, especially as $X$ tends to zero.

The trace spectral representation connects the effective response to moment inequalities [1, 2]. Restricting the microstructure to a hierarchy of layers gives additional information. Each internal interface contributes a projection onto one normal. Milton's Problem 4 asks about approximating the entire conductivity function of an isotropic composite [3]. Bogdan reports an obstruction to that approximation [5, version 2]. Our question concerns the attainable moments within the laminate class itself. The distinction matters because a separation for whole functions need not determine the best relation between just two moments. Supplement B also examines a test using two conductivity readings from [5, version 1]. All four theorems below concern finite laminates or their stated mathematical models.

**Theorem 1. A prescribed shift below the staircase benchmark.** For every $0<f<1$ and every prescribed $0<\delta\le g/12$, there is a finite three-dimensional hierarchical laminate, isotropic at every positive contrast, with

$$
 0.3848490693458982<R<0.3848490693458983<2/(3\sqrt3).
$$

The same ratio $B/A^{3/2}$ occurs in the finite model of §1 with $H_0=0$. The reference coefficient $2/(3\sqrt3)=0.38490017945\ldots$ is the limit for the ordinary staircase. Two successive choices of split normal followed by branch-dependent coats give a decrease of about $5.11\times10^{-5}$.

**Theorem 2. Strict improvement at every positive angular tolerance.** Given any $\varepsilon>0$, one can obtain $R<2/(3\sqrt3)$ with every normal making angle at most $\varepsilon$ with a signed axis of one orthogonal frame. This holds for every $0<f<1$ and every prescribed $0<\delta\le g/12$, with isotropy at every positive contrast. The gain may shrink with $\varepsilon$. The proof in §5 uses a separate family and does not require the parameter table for Theorem 1.

**Theorem 3. A bound at every shift.** For every finite three-dimensional two-phase hierarchical laminate, with arbitrary normals and no isotropy condition,

$$
 Y\ge c_G X^{3/2},\qquad c_G=\sqrt{40/369}=0.32924319\ldots .
$$

The bound is uniform in the depth and fraction. It passes to limits of the pairs $(X,Y)$. Expressed as a lower bound on $V$, it is positive for $0<\delta<40g/369$.

**Theorem 4. A stronger limiting estimate.** Put $c_S=\sqrt{500000/4229361}=0.34383305\ldots$. In the finite model of §1, with any admissible $H_0$, and in physical laminates, respectively, we have

$$
 B\ge c_S A^{3/2},\qquad
 X\le c_S^{-2/3}Y^{2/3}+\sqrt{22XY/3}.
$$

Consequently $\liminf R\ge c_S$ along any sequence of physical trees with $X>0$ tending to zero. Both the depths and the fractions may vary. If every selected increment of $H$ annihilates its split normal, $R\ge c_S$ holds at every positive shift. The constructions in §§2–5 satisfy this extra condition.

### What the two bounds leave open

**Reading the bounds.** At any fixed fraction define $D(f)$ as the limit as $\eta\downarrow0$ of the infimum of $R$ over finite trees with $0<X<\eta$. The sets are nonempty by Theorem 1 and the limit exists by monotonicity. For the finite model use the infimum of $B/A^{3/2}$ over $A>0$. Separate estimates for the two problems give the same bracket without assuming equality of the infima.

| Infimum | Lower bound | Upper bound |
|---|---:|---:|
| Finite model, arbitrary normals | $c_S$ | $<0.3848490693458983$ |
| Physical $D(f)$, arbitrary normals | $c_S$ | $<0.3848490693458983$ |
| Physical trees, all positive shifts at fixed $f$ | $c_G$ | $<0.3848490693458983$ |
| Fixed-frame model or corresponding physical small-shift infimum, from [4] | $4/\sqrt{135}$ | $2/(3\sqrt3)$ |
| Earlier physical comparison at all shifts, from [4] | $2/\sqrt{45}$ | $2/(3\sqrt3)$ |

The last two rows record earlier comparisons [4]. For the physical fixed-frame upper comparison, the staircase of §§2–3 can also be padded as in §4 at all sufficiently small positive shifts. The four theorems above have proofs here. The brackets leave open the sharp constants, equality between the model infimum and $D(f)$, existence of the limit of the infimum at **exactly** $X=x$ as $x\downarrow0$, and a strict separation between the two normal classes. Theorem 2 allows the angular tolerance to tend to zero. It gives no fixed positive improvement in that limit.

**Proof guide.** Section 1 sets up both path laws. Sections 2–4 prove Theorem 1 and §5 proves Theorem 2. Sections 6–7 give a common split inequality, §§8–9 give two stopping arguments with exact scalar certificates, and §10 finishes Theorems 3 and 4. Section 11 bounds what these particular scalar comparisons can achieve. Section 12 and Supplements A–C describe restricted problems.

## 1. Normalization and elementary constructions

Consider a finite binary tree of laminations in three dimensions. Its leaves have scalar conductivities $1+h$ and $1$, with $h>-1$. At each internal node the child composites form layers with positive volume shares summing to one and unit normal $n$. At a perfect interface the child mean fields have equal tangential components and the mean fluxes have equal normal components. The parent field and flux are the corresponding volume averages.

Let $\chi$ indicate the phase with conductivity $1+h$. Write $f=E_{\rm raw}\chi\in(0,1)$ and $g=1-f$, where $E_{\rm raw}$ denotes volume averaging. The effective tensor $\mathcal K(1+h)$ defines the normalized trace spectral probability $\nu$ by

$$
 \frac{\operatorname{tr}\mathcal K(1+h)}3
 =1+fh-\frac{fgh^2}3\int_{[0,1]}\frac{d\nu(t)}{1+ht}.
$$

Write $q$ and $V$ for its mean and variance. Set

$$
 \delta=q-g/3,\qquad X=g\delta,\qquad Y=g(V+\delta^2).
$$

### The finite model

All node matrices are real symmetric $3\times3$ matrices. Write $|\cdot|$ for the Euclidean or Frobenius norm, $I$ for the identity and $N=nn^\top$ for a normal projector. Each node of a finite binary or unary tree has states $P,H$ with
$Q=P+H\succeq0$ and $\operatorname{tr}H=0$. We call $Q$ the budget. The initial $P_0$ is scalar. A prime denotes a child, $E_c$ the conditional expectation over children, and $E$ expectation along a path. The child probabilities are positive and sum to one. The split rules and cost are

$$
 P'=P+\xi N,\qquad d=-E_c\xi\ge0,\qquad
 E_cH'=H,\qquad (H'-H)n=0,\qquad C=d|Hn|^2.
$$

At each leaf $P_T=-H_T$. Define $A=E|H_T|^2$ and $B=E\sum C$, summing over the steps of the path. In the fixed-frame subclass all matrices are diagonal in a common orthonormal frame and each normal is a coordinate axis. Scaling $P,H$ by a positive factor scales $A,B$ by its square and cube respectively.

### From the physical response to the path variables

On the leaf space with its volume weights, associate to each split the scalar Haar function that is constant on each child, supported on the parent, of mean zero and unit norm. The split functions form an orthonormal basis of the mean-zero scalar fields. Project each column of a matrix field onto each split function, multiply its vector coefficient by the corresponding $N$, and sum the results over splits. Denote this orthogonal projection by $\Gamma$. Let $\|\cdot\|$ be the resulting volume-averaged $L^2$ norm.

For the three unit loadings write $\mathcal E$ for the field matrix with root mean $I$. The transmission conditions imply that its coefficient at every split lies in the normal direction column by column. The corresponding flux coefficient has zero normal component. Consequently
$\Gamma\mathcal E=\mathcal E-I$ and $\Gamma[(1+h\chi)\mathcal E]=0$. Hence $\mathcal E=I-h\Gamma(\chi\mathcal E)$.

Set $v=\chi I$, $\mathcal T=\chi\Gamma\chi$, $W=\Gamma v$ and $M=\chi(W-gI/3)$. The operator $\mathcal T$ is a positive contraction, and $\chi\mathcal E=(I+h\mathcal T)^{-1}v$. Let $\omega$ denote the spectral measure of $\mathcal T$ at $v$ divided by $f$. It has mass $3$. The Haar expansion gives $\operatorname{tr}W=\chi-f$. Since each $N$ has Frobenius norm one,

$$
 \langle v,\mathcal T v\rangle=\|W\|^2
 =\|\chi-f\|^2=fg .
$$

Thus $\int t\,d\omega(t)=g$. The normalized trace of the averaged flux is $1+(fh/3)\int (1+ht)^{-1}\,d\omega(t)$. Separating the constant in the integrand shows that $d\nu(t)=t\,d\omega(t)/g$ is the probability in the trace formula. Its moments, hence the measure on $[0,1]$, are determined by the response near $h=0$.

Since $M=(\mathcal T-g/3)v$ and $\chi M=M$, we obtain

$$
 \begin{aligned}
 \|M\|^2/f &= \int(t-g/3)^2\,d\omega(t)=X,\\
 \|\Gamma M\|^2/f &= \int t(t-g/3)^2\,d\omega(t)=Y.
 \end{aligned}
$$

In particular $X\ge0$. Fix $\ell>0$. At each node of fraction $p=E_{\rm node}\chi$, where $E_{\rm node}$ is the volume average within the node, define

$$
 P=(gI/3-E_{\rm node}W)/\ell,\qquad J=E_{\rm node}M/\ell,\qquad H=J/p\quad(p>0).
$$

A node with $p=0$ has $J=0$ and carries no selected probability. At a positive-mass node with raw child shares $s_i$, use the selected probabilities $s_i p_i/p$ for $E_c$ and the corresponding path law for $E$. This conditions the raw law on $\chi=1$. Then $H$ is a trace-free martingale, $P_0=gI/(3\ell)$, $\operatorname{tr}P=(1-p)/\ell$, and $P_T=-H_T$ at selected leaves.

Let $\Gamma_{\rm node}$ use the splits of the subtree rooted at this node. On that subtree $W-E_{\rm node}W=\Gamma_{\rm node}(\chi I)$. For every vector $v_0$,

$$
 \ell Q=\frac1pE_{\rm node}[\chi\Gamma_{\rm node}(\chi I)],\qquad
 \ell v_0^\top Qv_0=\frac1p E_{\rm node}|\Gamma_{\rm node}(\chi v_0)|^2\ge0 .
$$

At a split the change in the mean of $W$ on child $i$ is $(p_i-p)N$. The contribution to $\|\Gamma M\|^2$ equals the raw parent mass times the raw variance of $\ell J_i n$. Dividing by $f\ell^3$ and factoring out the selected parent probability gives the physical rules

$$
 \begin{aligned}
 P'&=P+(p-p')N/\ell,\qquad
 C=\frac{\sum_i s_i|J_i n|^2-|Jn|^2}{p\ell},\\
 A&=E|H_T|^2=X/\ell^2,\qquad B=E\sum C=Y/\ell^3.
 \end{aligned}
$$

We use these physical rules directly. The finite model imposes the additional condition $(H'-H)n=0$, which can fail on selected edges of a physical tree.

### Realizing the elementary operations

For $v\ne0$ write $[v]=vv^\top/(v^\top v)$. A coat decreases $P$ and $Q$ by $dN$ at fixed $H$. In the equal-fraction splits constructed below, $P$ stays fixed and the conditional mean of $H$ is unchanged. We additionally impose $(H^\prime-H)n=0$ in each child. This makes the cost zero. Equal fractions alone do not imply this column condition.

At a physical split $-E_c\xi=\operatorname{Var}_{\rm raw}(p')/(p\ell)\ge0$ for $\xi=(p-p')/\ell$. When $(H'-H)n=0$ on the selected edges, the displayed physical cost reduces to $d|Hn|^2$. Discarding zero-mass paths then gives a model tree.

Conversely, the elementary operations realize the examples exactly. Prescribe $p=1-\ell\operatorname{tr}Q$ and start at $P_0=gI/(3\ell)$, $H_0=0$. For a coat the continuing child has fraction $p+\ell d$ and raw share $p/(p+\ell d)$, with a pure unselected sibling. At fixed $P$ the children have fraction $p$, with raw shares equal to path shares. At zero budget use a pure selected leaf. The prescribed $P$ has the correct initial state and increments. The terminal condition and conditional averaging recover the prescribed $H$. Substitution gives the model costs at both operations. These operations require a positive fraction on every continuing branch, verified below by the choice of scale.

## 2. The staircase and its exit probabilities

Fix integers $n\ge2$ and $M\ge1$. In §§2–5 $n$ denotes the mesh denominator. Write $a$ for a diagonal matrix, also identified with its entries, initially zero. Distinguish a coordinate $i$. The staircase states have

$$
 S=\operatorname{tr}a,\qquad P=2(I-a),\qquad H=a-S[e_i].
$$

Each increment adds $h=1/n$ to $a_j$ for $j\ne i$. Coat along $j$ by $2h$, then split along the remaining coordinate into the two new states distinguished by $i$ and $j$, in proportions $S/(S+h),h/(S+h)$. The new mean of $H$ is the old $H$, and the normal column stays fixed. Omit any zero share.

At a round boundary the entries are $(m,t,t)$ in some order, $m\ge t$. Stop when $m+t=1$. If $m>t$ and the large coordinate is distinguished, increment both smaller ones successively. Otherwise increment a largest nondistinguished coordinate. At a tie choose any such coordinate. This raises $m+t$ by $h$ in each round, preserving all pair sums at most one even between increments. The distinguished budget is $2-a_i-S\ge0$ by the two pair bounds containing $i$. The other budgets are $2-a_j$ and pay the required coats. The rule takes $n$ rounds. At exit $t=j/n$ for some $1\le j\le\lfloor n/2\rfloor$.

For $j\ge1$, after $l\ge2$ rounds let $b_l(j)$ denote the mass when the distinguished coordinate is uniquely large and $s_l(j)$ the other mass, including ties. Then

$$
 b_l(j)=\frac{3j}{(l+j-1)(l+j)}\quad(2j<l),\qquad
 s_l(j)=\frac{3(l-j)}{(l+j)(l+j-2)}\quad(2j\le l).
 \tag{1}
$$

All out-of-domain entries are zero. Indeed the second round ends in a tie with $j=1$. For a nontie output at round $l+1$, put $d=l+j+1$. Single increments send probability $1/d$ to a newly distinguished large coordinate. Two consecutive increments keep the old large coordinate distinguished with probability $(d-2)/d$. Therefore

$$
 b_{l+1}(j)=\frac{s_l(j)+(d-2)b_l(j-1)}d,\qquad
 s_{l+1}(j)=\frac{(d-1)s_l(j)+2b_l(j-1)}d .
$$

A tie output at $l+1=2j>2$ receives exactly $b_l(j-1)=1/(3j-2)$. Substitution proves (1).

Two accounting identities will be useful. The total prefix cost conditional on exit index $j$ is

$$
 C_j=\frac1{3n^3}\sum_{v\in(n-j,j,j)}v(v-1)(2v-1),
 \tag{2}
$$

where repeated entries count separately. Indeed each increment costs $2h a_k^2$ on the coordinate being increased. Also define

$$
 W(a,H)=-1+\operatorname{tr}\big(\tfrac23 a^3-2a^2 H\big).
$$

It is affine in $H$ at fixed $a$. At each increment the expected change of $W$ plus cost equals $2h^3/3$, by expanding at $H_{kk}=a_k$. Consequently

$$
 E(C_j+W_{\rm exit})=-1+E[2(n+j)/(3n^3)]\le -1+1/n^2.
 \tag{3}
$$

This identity applies along the prescribed prefix. It makes no global subsolution assertion about this polynomial.

## 3. Clearing one direction and finishing in its orthogonal plane

Take an incoming $Q=P+H$ and a nonzero vector $u$. If $u^\top Q u>0$, a single coat with direction $Qu$ and size $|Qu|^2/(u^\top Q u)$ leaves

$$
 Q'=Q-\frac{Quu^\top Q}{u^\top Q u}\succeq0,\qquad Q'u=0 .
$$

This is a projection after factoring out $Q^{1/2}$. If $Qu=0$ omit the coat. Write $x,y$ for the plane eigenvalues of $Q'$, $\lambda=1+\operatorname{tr}([u]H)$, and assume $\lambda\ge0$. Define

$$
 X_1=\min(x,\lambda),\quad X_2=\min(y,\lambda),\quad
 r_0=(X_1+X_2-\lambda)_+,\quad F=\operatorname{tr}[(Q-I)H^2],
$$

$$
 D=\tfrac13[\lambda^3-(\lambda-x)_+^3-(\lambda-y)_+^3+(\lambda-x-y)_+^3].
$$

The following finite continuation, counted from **before** the first coat, has conditional moments

$$
 A_c=|H|^2+2X_1X_2-r_0^2(1+1/M),\qquad
 B_c-A_c=F-D+r_0^3/(3M^2).
 \tag{4}
$$

First coat the two plane eigenvalues down to $X_1,X_2$. Put $s=X_1+X_2$. Split at fixed $P$ to the permutations of $(s-r_0,r_0)$, with the shares giving the current mean, which are unique when the targets differ. Omit a degenerate split. The split normal is $u/|u|$ and $H$ changes by the same plane increment as $Q$. If $r_0=0$ exhaust the remaining rank-one budget. Otherwise put $h_0=r_0/M$. At each pair $(\lambda,jh_0)$ for $j=M,\ldots,1$, coat the first entry by $h_0$ and split to the permutations of $(\lambda,(j-1)h_0)$ with the required mean. Both entries of $(\lambda-h_0,jh_0)$ lie between the two targets. Reorder locally and finish at rank one by a coat. This algorithm specifies every branch without enumerating the leaves.

To verify (4), at fixed $P$ a centered plane increment $L$ has $L^2=\alpha^2(I-[u])$ and $\operatorname{tr}L^3=0$. Thus at current trace $s$ the expected increments of $|H|^2$ and $\operatorname{tr}(QH^2)$ are

$$
 2 E_c\alpha^2,\qquad (s-2(\lambda-1)) E_c\alpha^2 .
$$

The second follows by expanding the trace, using $E_cL=0$ and $\operatorname{tr}H=0$. No commutation of $Q,H$ is required. The initial permutation has variance $(X_1-r_0)(X_2-r_0)$, and the subsequent ones have variance $h_0(\lambda-jh_0)$. Summation gives $A_c$. Equivalently, the change of $F$ at a split is $(s-2\lambda)E_c\alpha^2$. This equals the change of $D$ by cubic expansion with both entries in $[0,\lambda]$. Each coat's cost cancels the drop of $F$. The caps leave $D$ unchanged, each of the $M$ small coats decreases it by $h_0^3/3$, and the rank-one finish has $D=0$. At zero budget $F=-|H|^2$, proving (4).

For ordinary staircase exits relabel $a=\operatorname{diag}(t,t,1-t)$. The distinguished coordinate is 3 for a uniquely distinguished large entry, and 2 otherwise, with ties relabeled accordingly. Use $u=e_3$. For the former case $(x,y,\lambda)=(2-t,2-t,1-2t)$, for the latter $(2-t,1-2t,2-t)$. In both cases substitution gives $F-D=W(a,H)$ and $r_0=1-2t$. Thus the ordinary exit matches (3) up to the stated finite loss.

**The staircase benchmark.** For the ordinary large and small exits, (4) gives $A_c=1-4t+10t^2$ and $5-8t+2t^2$, respectively, each with $(1-2t)^2/M$ subtracted. In (1), $n b_n(j)$ and $n s_n(j)$ differ from $3t/(1+t)^2$ and $3(1-t)/(1+t)^2$ by $O(1/n)$ uniformly on their respective ranges. The single tie affects the sum by at most $O(1/n)$. The resulting Riemann sum gives

$$
 A=3\int_0^{1/2}\left(8t-10+\frac{15}{(1+t)^2}\right)\,dt
   +O(n^{-1}+M^{-1})=3+O(n^{-1}+M^{-1}).
$$

Equations (3)–(4) now give $B\to2$ as both mesh sizes tend to infinity, and $B/A^{3/2}\to2/(3\sqrt3)$.

## 4. Oblique replacements

At a small-coordinate exit with $0<t\le1/4$, retain the labeling above. Put $S=1+t$, $a=\operatorname{diag}(t,t,1-t)$, $P=2(I-a)$, $J_2=[e_2]$. For a slope $z>0$ define

$$
 E_z=[(1,0,z)^\top],\quad T(r)=rE_z+(S-r)J_2,\qquad H(r)=a-T(r).
$$

The incoming field is $H(0)$. Split at unchanged $P$ into two such fields using $z=2/7$ and the data below. Each branch then uses §3 with $u=(k,0,1)^\top$.

| Branch | Probability | $r$ | $k$ |
|---|---:|---:|---:|
| Positive | $3/43$ | $2/5$ | $-7/100-9t/50$ |
| Negative | $40/43$ | $-3/100$ | $33/[4000(1-2t)]$ |

The weighted $r$ is zero and the normal $(-z,0,1)^\top$ is annihilated by $E_z-J_2$. Thus the split is legal provided both budgets are positive semidefinite. The two different clearing directions after this split are the essential feature. At all other exits use the ordinary continuation.

For a reproducible reduction set $D_t=1-2t$ and $G=I+H(r)$. Its $13$ block and the corresponding block of $Q$ are

$$
 \begin{aligned}G_{13,13}&=\begin{pmatrix}g_1&w\\w&g_3\end{pmatrix}
 =\begin{pmatrix} S-r/(1+z^2)&-rz/(1+z^2)\\-rz/(1+z^2)&2-t-rz^2/(1+z^2)\end{pmatrix},
\\ Q_{13,13}&=\begin{pmatrix}m&w\\w&h\end{pmatrix}
 =G_{13,13}+\operatorname{diag}(D_t,-D_t).\end{aligned}
$$

The second coordinate gives $G_{22}=r$, $Q_{22}=x=D_t+r$. The Schur reduction and the parameter in (4) give

$$
 y=\frac{(mh-w^2)(1+k^2)}{mk^2+2wk+h},\qquad
 \lambda=\frac{g_1 k^2+2wk+g_3}{1+k^2}.
 \tag{5}
$$

For each branch the programs check $x>0$, $m>0$, $mh-w^2>0$, $\lambda>0$. Use $e_2$ and the direction $(1,0,-k)^\top$ for the two plane axes. This checks actual states at the discrete exits used in the theorem.

**First witness.** Take $n=M=1000$. At all 250 replaced exit indices the mean of $F-D$ in the two branches is below the incoming $W$ by more than $1/30000$. The selected mass of these exits is greater than $1/2$, and $r_0\le2$ everywhere. Equations (3) and (4) yield

$$
 B-A<-1+1/n^2-1/60000+8/(3M^2)<-1.
$$

For $A>0$ the maximum of $(A-1)/A^{3/2}$ is $2/(3\sqrt3)$, at $A=3$. This proves strict improvement. A forward law recursion and a second computation summing coat costs and permutation variances agree in exact rational arithmetic. They give $A=2.99788062058\ldots$, $B\approx1.99786030268$ and $0.38489619300790<B/A^{3/2}<0.38489619300791$.

### Two successive oblique splits

**Witness covering the whole stated shift interval.** Take $n=10000$, $M=20000$. Keep the staircase of §2. At the small-coordinate exits with $1\le j\le4899$ we now allow the split normal to have three nonzero components. All other exits use the ordinary continuation of §3. This prescription covers the 4,999 large-coordinate classes and the 5,000 small-coordinate classes, including the final tie at $j=5000$.

For each split choose five rational inputs $(n_1,n_2,\alpha,\beta,p)$, where $p$ now denotes the first child's probability. Write $w_i=e_i-n_i e_3$ for $i=1,2$ and put

$$
 \eta=-\frac{\alpha(1+n_1^2)+2\beta n_1n_2}{1+n_2^2},
 \qquad L=\alpha w_1w_1^\top+\beta(w_1w_2^\top+w_2w_1^\top)+\eta w_2w_2^\top .
$$

Then $\operatorname{tr}L=0$ and $L(n_1,n_2,1)^\top=0$. At fixed $P=2(I-a)$ send the **current** field $H$ to $H+(1-p)L$ and $H-pL$ with shares $p,1-p$. Their mean is $H$ and the normal column is preserved. The initial field here is $\operatorname{diag}(t,-1,1-t)$.

**Effect of the second split.** A separate comparison at $t=1/200$ isolates this effect. Fix the first split and its continuation data at row 0 of `parameters.csv` in the two-stage directory. Leave the lighter child unchanged. In the heavier child use a second split with

$$
(n_1,n_2,\alpha,\beta,p)
=(0.34890952,0.31847190,0.26160431,0.17741887,0.83805774).
$$

The clearing directions in the two new children are $(0.00114106,-0.00058435,1)$ and $(0.12306467,-0.02660501,1)$. Use $M=20000$. Every decimal specifies an exact rational. The second split has a different normal from the first and a nonzero increment. For the change in conditional $B-A$, new minus old, `compare_local.py` verifies

$$
-0.000210738659 < \Delta(B-A) < -0.000210738658.
$$

**Construction for Theorem 1.** Return to all 4,899 modified exits. Use row $k=\lfloor j/100\rfloor$ of `construction/two_stage/candidates.txt`. Discard the row index and two diagnostic scores. Parse the remaining 23 decimal numbers as exact rationals in blocks of 5, 9 and 9. The first block specifies the first split. The two other blocks apply in its first and second child respectively. In each such block the first five numbers specify the next split, and the remaining four specify the two clearing vectors $(u_1,u_2,1)^\top$ and $(v_1,v_2,1)^\top$. The four grandchildren now use §3. The proof needs only the saved parameters and makes no assumption that they minimize the ratio.

The finite checks in `two_stage/check.py` give $0<p<1$, positive definite child budgets $Q$ by Sylvester's criterion, and $\lambda\ge0$ in every modified branch, checking both stages. At an ordinary large-coordinate exit $Qe_3=0$, so the clearing coat is omitted. At the final tie $Q=\operatorname{diag}(3/2,0,3/2)$ is singular but $e_3^\top Qe_3>0$. These checks and the construction of §3 guarantee legality through to zero budget.

To compute (4), write $C=Q'$ for the budget after the first coat, $s=\operatorname{tr}C$ and $e$ for the sum of its three principal minors of order two. Since $Cu=0$, its plane eigenvalues are $s/2\pm\sqrt{s^2/4-e}$. For each rational radicand $d\ge0$, take $T=10^{32}$ and $m=\lfloor\sqrt{\lfloor T^2d\rfloor}\rfloor$ by integer square root. The closed interval $[m/T,(m+1)/T]$ contains $\sqrt d$. One may collapse it to its left endpoint if $m^2=T^2d$. Use rational interval arithmetic in (4), retaining $x+y=s$ exactly in the last positive part of $D$. Minima, positive parts and powers of nonnegative quantities preserve order. Subtraction uses the opposite endpoint of the subtrahend.

Average the conditional moments within each class, add the prefix cost (2) to its conditional cost $B_c$ and multiply by the weight (1). For each resulting interval $[l,h]$ accumulate $\lfloor Tl\rfloor$ and $\lceil Th\rceil$ separately. The 9,999 classes have total probability one and give

| Quantity | Lower integer | Upper integer |
|---|---:|---:|
| $10^{32} A$ | 300697515814690524910451772936271 | 300697515814690524910451772946274 |
| $10^{32} B$ | 200671270828257148674892970854720 | 200671270828257148674892970864721 |

In particular $A>3$. Squaring the proposed ratio endpoints and comparing them against $B^2/A^3$ gives

$$
\begin{aligned}
3.0069751581469052 &< A < 3.0069751581469053,\\
2.0067127082825714 &< B < 2.0067127082825715,\\
0.3848490693458982 &< B/A^{3/2} < 0.3848490693458983.
\end{aligned}
$$

The proof uses the weighted sum. At the last modified exit $j=4899$ the conditional difference $(B_c-A_c)-W$ is slightly positive, approximately $2.57\times10^{-7}$. No gain at each individual exit is assumed.

The second implementation, `two_stage/audit.py`, shares the parameter table and the analytic exit and split identities. It computes the product of the plane eigenvalues as $\det(Q)|u|^2/(u^\top Q u)$ on modified branches by the Schur determinant formula. It sums the permutation variances of §3 and their contributions to $\operatorname{tr}(QH^2)$ directly. This gives the same ratio enclosure without evaluating $F-D$.

**Physical realization of the full-range example.** Given $0<X=g\delta\le g^2/12$, set $\ell=\sqrt{X/A}< g/6$. At $H=0$, three outer coats decrease $P=gI/(3\ell)$ to $2I$ for zero cost. All continuing fractions are at least $f>0$ since the budget trace never increases under the two elementary operations. Section 1 gives the desired $X,Y$. 

For all-contrast isotropy, mix equal copies related by a half-turn about axis one, using it as the normal. In coordinates placing this axis last, tensors with blocks $(C,\pm w,a_0)$ give $\operatorname{diag}(C-ww^\top/a_0,a_0)$ by matching tangential fields and normal fluxes. Repeating about axis two diagonalizes the response. Mix equally with its first-two-axis exchange using normal three, then relabel as $(d,e,e)$. Mix this with its first-two-axis exchange in proportions $1/3,2/3$ using normal three. Finally mix equally with its last-two-axis exchange using normal one. These last three splittings are arithmetic averages because the normal columns agree. They produce a scalar response for every positive contrast. All rotations can be signed permutations. Every copy has the same scalar incoming $P$ and zero incoming $H$, so each added split preserves the two path moments exactly.

In fact $A/36>0.0835270877$, so the same scaling works throughout $0<\delta\le0.0835270877g$.

## 5. Why arbitrarily small rotations suffice

This argument gives a second, analytic disproof of staircase sharpness. Keep the notation of §§3–4, now letting $z\downarrow0$. At small-coordinate exits with $1/5\le t\le23/100$ use

$$
 (r_+,k_+)=(2/5,-z/3),\qquad (r_-,k_-)=(-z/5,0),\qquad
 p_+=z/(2+z),\quad p_-=2/(2+z).
$$

Again the mean of $r$ vanishes and $(-z,0,1)^\top$ gives the normal. Let $L_\pm=F-D-W(a,H(r_\pm))$ before finite completion error. Cyclic expansion gives

$$
 3L_\pm=g_1^3+g_3^3+3w^2(g_1+g_3)+r^3-2\{r^3+(S-r)^3\}-3D .
 \tag{6}
$$

Here the eigenvalues of $T(r)$ are $r,S-r,0$. The signed cube of the negative eigenvalue is essential. The weighted $W$ equals the incoming value by affinity.

At zero slope both budgets are positive definite, uniformly on the interval. In both branches $x<\lambda<x+y$ at zero slope. In the positive branch $\lambda-y=2/5$ there. In the negative branch $y-\lambda=z/5+O(z^2)$, which selects the correct side of the positive-part cube. All denominators stay bounded away from zero, so the expansions below are uniform. Inserting (5) into (6) gives

$$
 L_+=\frac{6500t^3+5600t^2-2275t+69}{5625(1+t)}z^2+O(z^4),
 \qquad L_-=\frac{z^3}{375}+O(z^4).
$$

For example one may expand $(1+z^2)^{-1}=1-z^2+O(z^4)$ and the normalized denominator $(mk^2+2wk+h)/(1+k^2)=S+\Delta$, with $\Delta=O(z^2)$, using $1/S-\Delta/S^2$ for its inverse through degree three. The positive branch uses $3D=\lambda^3-(\lambda-x)^3-(\lambda-y)^3$. The negative branch omits the last term. The companion `near_frame.py` performs these rational operations symbolically. Therefore

$$
 p_+ L_+ +p_- L_-=
 \frac{6500t^3+5600t^2-2245t+99}{11250(1+t)}\,z^3+O(z^4).
$$

The coefficient at $1/5$ is $-37/6750$. The numerator is increasing throughout the interval and its value at $23/100$ is below $-(3/1000)\cdot11250(1+23/100)$. Thus the leading coefficient is uniformly below $-3/1000$.

Use $n=M=\lceil z^{-3}\rceil$. Formula (1) gives selected mass bounded below independently of $z$ on this interval. Indeed each eligible index has mass at least $3(1-0.23)/[n(1+0.23)^2]$ and there are at least $0.03n-1$ such indices. All $r_0$ are bounded. The prefix and finite finish errors are $O(z^6)$ from (3) and (4). For some absolute $c>0$ and every sufficiently small $z>0$,

$$
 B-A\le-1-cz^3,\qquad
 \frac{B}{A^{3/2}}\le\frac{2}{\sqrt{27(1+cz^3)}}.
$$

The second inequality maximizes $(A-1-cz^3)/A^{3/2}$ over $A>0$.

### Keeping the shift interval fixed

To reach $\delta=g/12$ by the padding in §4 it suffices to show $A>3$. The mesh above makes the error in the ordinary value of $A$ only $O(z^3)$. We compare its leading term to the new one on the modified exits. Let $A_\infty$ denote (4) without the term $-r_0^2/M$. Write $\Lambda=2-t$, $D_t=1-2t$ and $\theta=z^2/(1+z^2)$. The ordinary value is $|H(0)|^2+2D_t\Lambda-D_t^2$. Direct expansion of the split field gives

$$
 |H(r)|^2-|H(0)|^2=2r^2-2r(S+D_t\theta).
$$

In the negative branch $x=D_t+r$, $y>\lambda=\Lambda-r\theta$ and $r_0=x$. The change in $A_\infty$ is therefore

$$
 r^2-2r(2D_t+r)\theta=z^2/25+O(z^3).
$$

In the positive branch $x=D_t+r$, $y=\Lambda-r+O(z^2)$ and $\lambda=\Lambda+O(z^2)$. Both plane eigenvalues lie below $\lambda$ and $r_0=D_t+O(z^2)$. The constant terms cancel since $\Lambda-D_t=S$, leaving a change of order $O(z^2)$ with probability $O(z)$. The conditional weighted increase is $z^2/25+O(z^3)$ uniformly on the modified interval. The omitted finite completion terms are $O(1/M)$. More explicitly the modified mass tends to

$$
 m_*=\int_{1/5}^{23/100}\frac{3(1-t)}{(1+t)^2}\,dt
     =\frac5{41}-3\log(41/40)>0
$$

with error $O(1/n)$ by (1). Thus $A=3+m_* z^2/25+O(z^3)>3$ for all sufficiently small $z>0$. The companion program `angle_range.py` checks the ordinary limiting integral and the branch identities used in this calculation.

All added normals are $O(z)$ from a signed coordinate direction. In particular the first coat points along $Qu=S e_3+O(z)$, with $u=(k,0,1)^\top$, and the plane axes can be taken exactly as in §4 even at a tie. The original staircase, padding and isotropization use axes or signed permutations. Choose $z$ small enough for the desired tolerance. Then $\ell=\sqrt{g\delta/A}<g/6$ throughout $0<\delta\le g/12$. Padding and isotropization prove Theorem 2 on the full stated interval. This does not decide what happens at zero angular tolerance.

**A finite example below $0.46^\circ$.** The preceding argument uses a family with a finer mesh as the angle decreases. We now give a separate finite check of strict improvement, without asserting the full shift interval for this particular mesh. A positive fourth-order correction helps explain why the asymptotic gain can be hard to see on a coarse mesh. On the negative branch put $d=z^3/[5(1+z^2)]$. Then $\lambda=g_3$, $g_1=S-r_- - d$ and $\lambda-x=S-r_-+d$. For $x<\lambda<y$, equation (6) therefore gives

$$
 L_-=-r_-^3/3+(3-r_-)w^2+2(S-r_-)d^2
     =z^3/375+3z^4/25+O(z^5).
$$

If $c(t)$ denotes the weighted cubic coefficient above, then multiplication by the two probabilities gives

$$
 p_+L_++p_-L_-=c(t)z^3+\bigl(3/25-c(t)/2\bigr)z^4+O(z^5).
$$

The prefix and completion errors also work against the gain. For a concrete example we choose the mesh separately from the slope.

Take $z=1/125$ and $n=M=10^6$. The 30,001 modified small-coordinate exit classes have $200000\le j\le230000$. The rational check in `near_finite.py` evaluates (5) and (6) at every such $t=j/n$. In both branches it verifies $x,m,mh-w^2>0$, $0<x<\lambda<x+y$, $0<r_0\le2$ and the prescribed sign of $\lambda-y$. At each index the weighted change is less than $-z^3/500$. The other exits have zero change before the completion error and $r_0=1-2t$. Since $s_n(j)$ in (1) decreases with $j$, the modified mass is at least $30001\,s_n(230000)=30001/654934$. Equations (3) and (4) yield

$$
 B-A+1 \le \frac{1}{n^2}+\frac{8}{3M^2}
          -\frac{30001}{654934}\frac{z^3}{500}
       =-\frac{42479399}{982401000000000000}
       <-4.3\times10^{-11}.
$$

This proves strict improvement for the finite tree.

For each modified branch the same check gives $wk+h>0$ and $|mk+w|\le z(wk+h)$. Thus $Qu=(mk+w,0,wk+h)^\top$ is within $\arctan z$ of $e_3$. The direction $u$ and the plane axes have slopes at most $|k|\le z$ relative to the corresponding axes. The split normal $(-z,0,1)^\top$ attains the maximal tilt $\arctan(1/125)<0.46^\circ$. Signed permutations preserve this bound.

## 6. A logarithmic matrix potential

The key to the two lower bounds is a choice of matrix test that can vary up to a stopping point. Freeze the test there and use a conditional estimate for the remaining subtree. The stopping rule determines which increments are controlled without an error term.

Here and below $h$ is a parameter of the test, independent of the contrast in §1. Allow any real $K$ and positive $b,h,\gamma$. We use these two choices, with all decimals exact. The column $C_*$ gives the target scalar comparison.

| Profile | $h$ | $K$ | $b$ | $\gamma$ | $C_*$ |
|---|---:|---:|---:|---:|---:|
| G, all shifts | $4/5$ | $-9/10$ | $181/500$ | $641/200$ | $41/30$ |
| S, small shifts | $1.58$ | $-2.216175$ | $0.3358392$ | $13.736015$ | $1.253144$ |

Use spectral functional calculus for

$$
 \phi(z)=-Kz^2+\tfrac b3z^3+2\gamma\{\log(1+z/h)-z/h\}.
$$

Define

$$
 \Psi_Z(P,H)=\operatorname{tr}\{P(ZH+HZ-Z^2)+\phi(Z)+\phi'(Z)(H-Z)\},
 \qquad \Psi=\max_{Z\succeq0,\ Z\succeq H}\Psi_Z .
$$

Here $\phi'$ is the scalar derivative applied spectrally. Coercivity follows from the leading term $-(2b/3)\operatorname{tr} Z^3$ on the positive cone. Maximizers are locally bounded. Perturbing by a small scalar multiple of the identity restores feasibility under changes of $H$, so the value is continuous.

**Positivity of a linear operator at the maximizer.** Put $T=Z-H$, $R=(hI+Z)^{-1}$, $S=P-KI+bZ$. In the Frobenius inner product on symmetric matrices define

$$
 \mathcal A(U)=SU+US-2\gamma RUR .
$$

Differentiating the objective gives $\nabla_Z\Psi_Z=-\mathcal A(T)$. Indeed the logarithmic contribution up to terms independent of $Z$ is $2\gamma\operatorname{tr}[\log(hI+Z)+R(hI+H)]$. Positive perturbations are feasible, so $M=\mathcal A(T)\succeq0$.

The matrix inequality $M\succeq0$ alone does not establish positivity of the operator $\mathcal A$. We also need the second variation. In §§6–7 $R$ denotes the resolvent and $S$ in the operator denotes a matrix.

Let $\Pi$ project onto $\ker T$. Compressing $M$ gives
$\Pi M\Pi=-2\gamma\Pi RTR\Pi$, hence $TR\Pi=0$ and $M\Pi=0$. The equation for $M$ then gives $TS\Pi=0$. Thus $R,S$ preserve the kernel and its orthogonal complement.

We claim $\langle U,\mathcal A(U)\rangle\ge0$ for every symmetric $U$. Otherwise the self-adjoint operator has a negative smallest eigenvalue $\mu$ with a nonzero positive semidefinite eigenmatrix $U$. Indeed replacing a Rayleigh minimizer by its spectral absolute value preserves its norm and $\operatorname{tr}(SU^2)$, while increasing or preserving $\operatorname{tr}(RURU)$ by expansion in the eigenbasis of $U$. Then

$$
 0\le\langle U,M\rangle=\mu\langle U,T\rangle\le0 .
$$

So $UT=0$ and $U$ is supported on the kernel. For the feasible perturbation $Z+sU$, $s>0$, the linear term vanishes. The second derivative is $-\langle U,\mathcal A(U)\rangle>0$. To see this, differentiate $-\mathcal A(T)$ in direction $U$ and pair with $U$. Terms from changing $S$ or $R$ vanish since $TU=TRU=0$. This contradicts maximality.

**Uniqueness.** For another feasible point $Z+F$, the linear term is nonpositive by the feasible segment. Beyond that linear term the polynomial part changes by

$$
 -\operatorname{tr}(SF^2)-b\operatorname{tr}(TF^2)-\tfrac{2b}3\operatorname{tr} F^3
 \le -\operatorname{tr}(SF^2)-\tfrac b3\operatorname{tr}(TF^2),
$$

since $T+F\succeq0$. Write $Y_0=R^{1/2}FR^{1/2}$ and $D_0=R^{1/2}TR^{1/2}$. The remaining change, divided by $2\gamma$, is

$$
 \operatorname{tr}\{\log(I+Y_0)-Y_0(I+Y_0)^{-1}
              -D_0Y_0^2(I+Y_0)^{-1}\}.
$$

This uses the determinant identity for the log trace and the resolvent identity for the inverse. In the eigenbasis of $Y_0$ each diagonal entry of $D_0$ is at least $\max(0,-y)$ for the corresponding eigenvalue $y>-1$. For $y>0$, $\log(1+y)-y/(1+y)<y^2/2$ by differentiation. For $-1<y<0$ the summand is bounded by $\log(1+y)-y+y^2<y^2/2$. Thus for $F\ne0$ the log remainder is strictly below $\gamma\operatorname{tr}(RFRF)$. The combined change is strictly less than $-\langle F,\mathcal A(F)\rangle/2\le0$. This proves uniqueness and hence continuity of the maximizer by local boundedness.

## 7. Split inequality with a moving constraint

**Split lemma.** For either set of rules in §1, the potential satisfies

$$
 \Psi(P,H)\le C+E_c\Psi(P',H'). \tag{7}
$$

We will use only a second variation on positive directions supported in $\ker T$ for this step. The stronger operator statement above gives uniqueness, used in §8. No derivative of the maximizer is assumed.

At any chord point the expression with a fixed test can be evaluated even if the test is infeasible away from that point. We will restore feasibility locally. For the model first go to the mean child $(P-dN,H)$, feasible by convexity of $Q\succeq0$. At fixed $Z$ the derivative of $\Psi_Z(P-sN,H)+s|Hn|^2$ is $|(H-Z)n|^2\ge0$. The constraint stays fixed. Maximizing the fixed-test inequality proves the drift step. On the subsequent centered model chord the fixed-test expression is affine because the increment of $H$ kills $n$. On a physical chord the raw variables $p,J,P$ interpolate linearly with $P+pN/\ell$ fixed. At fixed $Z$,

$$
 |Jn|^2+\ell p\Psi_Z(P,H)=|(J-pZ)n|^2+\text{an affine function}.
$$

A zero-mass endpoint has $J=0$. On the segment toward it $H$ is constant, so the scaled objective extends continuously by zero.

### Feasible tests in both directions

At an interior chord point parameterize each direction separately by $s\ge0$. In the selected direction put $D=\Pi\dot H\Pi$ and $U=D_+$, with $D=D_+-D_-$ and $D_\pm\succeq0$ of orthogonal supports. For the reverse direction recompute $D$ and $U$.

Take $Z_s=Z+sU+c_0s^2\Pi$. It is positive semidefinite. In the decomposition by $\ker T$ and its complement, the kernel block of $Z_s-H(s)$ is $sD_-+c_0s^2\Pi+O(s^2)$, the cross term is $O(s)$ and the complementary block stays positive definite. The Schur complement is positive semidefinite for large enough local $c_0$ and sufficiently small $s$. For a full kernel only the first block is needed. For a zero kernel the original test remains feasible. The physical chord $H(s)=J(s)/p(s)$ is smooth near every positive-mass interior point.

Compare $\Psi_{Z_s}(P(s),H(s))$ with $\Psi_Z(P(s),H(s))$ at the **same displaced state**. The linear variation in $Z$ and the term in $c_0$ vanish because $M\Pi=0$. The derivative of the test gradient at fixed $Z$ along the state is $\mathcal A(\dot H)-\dot PT-T\dot P$. When paired with $U$ the last two terms vanish and the first compresses to $\mathcal A(D)$. The difference is therefore

$$
 s^2\left(\langle U,\mathcal A(D)\rangle-\tfrac12\langle U,\mathcal A(U)\rangle\right)+o(s^2).
$$

Its coefficient equals

$$
 \tfrac12\langle U,\mathcal A(U)\rangle+2\gamma\operatorname{tr}(URD_-R)\ge0
$$

by the restricted second variation, $UD_-=0$ and positivity of the trace product. Curvature of $H(s)$ enters the kernel feasibility estimate at order two. In the objective difference, its contribution to the test gradient is multiplied by the $O(s)$ test displacement, giving order three.

### From the pointwise correction to a chord

Use $G=\Psi$ on the centered model chord, and $G=|Jn|^2+\ell p\Psi$ on the physical chord. In the latter expression the quadratic correction is multiplied by $\ell p>0$ at the interior point.

For either chord the sum of the two directional comparisons at any interior point $t$ gives

$$
 G(t+s)+G(t-s)-2G(t)\ge -o(s^2).
$$

Indeed both use the same original maximizer at $t$ and the fixed-test expression is convex on the chord. If $G$ exceeds its endpoint chord on $[\alpha,\beta]$, subtract that chord and add $\epsilon(t-\alpha)(t-\beta)$. For small $\epsilon>0$ the result still has a positive interior maximum, but at this maximum its centered second difference is at least $2\epsilon s^2-o(s^2)>0$, a contradiction. This proves the desired chord inequality. In the physical case subtract $|Jn|^2$ and divide by $\ell p$ to recover the selected shares and the variance cost. In the model combine the chord with the preceding drift. This proves the lemma.

## 8. Two stopping conditions

### Root preparation

One can prepend model steps of zero cost even to a physical tree. To obtain $H_0=0$ at a scalar $P_0$, first diagonalize $H_0$ and mix two copies exchanging a positive and a negative eigenvalue in proportions making one of those coordinates zero. The remaining two opposite entries can then be exchanged and averaged equally. Each split uses the unchanged coordinate as normal. Prepend three deterministic decrements at $H=0$ starting at $P=rI$ with $r$ large. These operations preserve $A,B$. At this prepared root the unique maximizer is zero. Indeed for $H=0$, $\Psi_Z$ is the spectral sum with scalar derivative $-2z(r-\pi(z))$ where

$$
 \pi(z)=-\phi''(z)/2=K-bz+\frac{\gamma}{(h+z)^2}.
$$

Take $r$ at least as large as both the original root scalar and $\pi(0)=K+\gamma/h^2$. The two thresholds are $2629/640$ for G and $820355573/249640000$ for S. The derivative is strictly negative at $z>0$ and $\Psi=0$ at the prepared root. Conjugate whole copies of the original tree when mixing. In the fixed frame use its axes, since $H_0$ is already diagonal there. For a physical tree this prefix is an auxiliary model argument. The identities of §1 apply within each physical copy.

### What is observed at a stop

Let $z_1\ge z_2\ge z_3$ be the eigenvalues of the maximizing $Z$. Use one of the following functions, initially strictly negative.

$$
 \begin{aligned}
 G:\quad &\mu(Z)=\min_{\substack{L=L^\top,\ \operatorname{tr}L=0\\ |L|=1}}
      \operatorname{tr}[(2Z-I)L^2],\\
 S:\quad &z_2+z_3-1 .
 \end{aligned}
$$

Continuity follows from §6 and compactness. Separate any model drift as in §7. From a negative state, when a selected endpoint has nonnegative value, insert the first zero on the segment to that endpoint and mark it. An edge with negative values at both ends needs no insertion even if an interior zero occurs, since (7) applies on the entire edge. Stop a remaining unmarked path at its leaf. Such a leaf is called a miss. Drifts subdivide by length.

For a centered chord let $s_i$ denote the ordinary model shares, and for a physical chord take the raw shares. Use $\theta_i\in(0,1]$ for the marked fraction along the segment and $\theta_i=1$ on uncut edges, including zero-mass edges. Insert a layer of intermediate nodes, with the same normal as the original split, by setting

$$
 \widetilde s_i=\frac{s_i/\theta_i}{\sum_j s_j/\theta_j},\qquad
 q_{ij}=\theta_i\mathbf1_{i=j}+(1-\theta_i)s_j .
$$

Then $\sum_i\widetilde s_iq_{ij}=s_j$. Omit zero shares and identify a deterministic row at $\theta_i=1$ with the original child. In the model the intermediate state is the $q_{ij}$ average of the original children. Both centered splits have zero cost and preserve the martingale and budget conditions. Indeed $Hn$ stays fixed and the intermediate budgets are convex combinations of the original ones.

In the physical case interpolate $(P,p,J)$ using $q_{ij}$. Write $\widetilde p_i=\theta_i p_i+(1-\theta_i)p$. A zero value gives zero selected weight. Keep this index in the raw law and omit it from selected averages. Only when $\widetilde p_i>0$ use the conditional law and budget formula

$$
 \beta_{ij}=\frac{q_{ij}p_j}{\widetilde p_i},\qquad
 \widetilde Q_i=\sum_{j:p_j>0}\beta_{ij}Q_j+
 \frac{\operatorname{Var}_{q_{i\cdot}}(p_j)}{\ell\widetilde p_i}N\succeq0 .
$$

These follow by substituting the common value of $P+pN/\ell$. The selected weight of $i$ is $\widetilde s_i\widetilde p_i/p$. The two normal increments of the field add to the old increment. Total variance of $Jn$ gives the old cost, including the selected weights.

The stopping history reveals the intermediate node $i$ and its state. The original child $j$ is drawn **after** that observation, with law $q_{i\cdot}$ in the model or $\beta_{i\cdot}$ under physical selection. Copies in different branches have separate histories. No further cuts are required below a mark. Every unmarked continuation advances along the finite original tree. This produces a finite refinement with unchanged $A,B$.

### Cost below the stop

Write $A_c$ for the conditional terminal second moment and $B_c$ for the remaining expected cost. 

Freeze a symmetric matrix $Z$ at a hit. On every step below it,

$$
 C\ge 2\operatorname{tr}[Z(PH-E_cP'H')]-\operatorname{tr}[Z^2(Q-E_cQ')].
$$

Subtracting the right side gives $d|(H-Z)n|^2$ in the model and $E_{\rm raw}|(J'-J)n-(p'-p)Zn|^2/(p\ell)$ physically. Summation, using $P_T=-H_T$ and martingale orthogonality, yields

$$
 B_c-A_c\ge\Psi_Z(P,H)-\Psi_Z(-H,H)-|H|^2
       +E_c^{\rm sub}\sum\operatorname{tr}[(2Z-I)(H'-H)^2].
$$

Here $E_c^{\rm sub}$ denotes expectation throughout the remaining subtree. The identity uses only the dependence of the test on $P$. At a hit $Z$ is the maximizer of the incoming state. At a missed leaf take the leaf maximizer, with zero remaining cost. In both cases the comparison needed is

$$
 |H|^2+\Psi_Z(-H,H)\le C_*. \tag{8}
$$

Define $f_*(z)=z^3-z^2-\phi(z)$. In the eigenbasis of $Z$, put $d_i=(Z-H)_{ii}\ge0$ with $\sum d_i=\sum z_i$. The expression in (8) equals

$$
 J_*=\sum_i[-f_*(z_i)+f_*'(z_i)d_i+(1-2z_i)d_i^2]
$$

plus $\sum_{i<j}2(1-z_i-z_j)|(Z-H)_{ij}|^2$. At an S hit all pair sums $z_i+z_j$ are at least one. At a G hit test $\mu$ on a matrix with just two equal off-diagonal entries to obtain the same conclusion. The added terms are therefore nonpositive at either hit.

At a missed leaf $P=-H$. Every orthogonal map fixing $H$ by conjugation leaves the optimization problem invariant. Uniqueness forces $Z$ to be scalar on each eigenspace of $H$ and to preserve each such space. Thus we can use a common eigenbasis and all off-diagonal terms vanish.

### Reduction for S

At fixed $d_1$ the expression is convex in $d_2$ with $d_2+d_3$ fixed, since the quadratic coefficient is $2(1-z_2-z_3)\ge0$. It suffices to take either endpoint. Write $x=z_1$ and label the other eigenvalues $t,r$, choosing $r$ for the coordinate with zero allocation. The resulting diagonal entries of $Z-H$ are $(u,1-u,0)(x+t+r)$, where $0\le u\le1$. We may enlarge the domain to

$$
 t,r\ge0,\qquad t+r\le1,\qquad x\ge\max(t,r).
$$

This includes the hits on $t+r=1$ and all missed leaves. The reduction uses no further restriction on $x$.

### Reduction for G

Write $z_1\ge z_2\ge z_3\ge0$ for the spectrum of $Z$ and $(p,q,w)=(2z_1-1,2z_2-1,2z_3-1)$. Write $s_i=2z_i-1$. In this basis

$$
 \operatorname{tr}[(2Z-I)L^2]=
 \sum_i s_i L_{ii}^2 + \sum_{i<j}(s_i+s_j)L_{ij}^2 .
$$

**Why an edge suffices.** At either endpoint there is a nonzero diagonal trace-free direction $\lambda$ with $\sum_i s_i\lambda_i^2\le0$. Indeed $\mu\le0$. If some $s_i+s_j\le0$ take $\lambda=e_i-e_j$. Otherwise the off-diagonal form is positive definite, so the diagonal restriction must have a nonpositive direction. Over the full simplex of $d_i\ge0$, $\sum d_i=\sum z_i$, the diagonal score is convex along that line, since its second derivative is $-2\sum_i s_i\lambda_i^2$. Its maximum occurs on some edge. The singleton simplex at trace zero is included. Test all three pairs $i<j$, putting $d_i=u\sum z_k$, $d_j=(1-u)\sum z_k$ and the remaining entry zero, $0\le u\le1$. The endpoint of the simplex segment need not be realizable as a matrix optimizer. This only enlarges the test.

**Coverage.** When $q\le0$ use chart 0 below. When $q>0$, the diagonal restriction of the trace-free form has matrix

$$
 \begin{pmatrix}p+w&w\\w&q+w\end{pmatrix}.
$$

Since $p\ge q>0$, this is positive definite whenever $w>-pq/(p+q)$. Thus $-1\le w\le -V$ with $V=pq/(p+q)\le1$. Set $U=q/p$. Then $0<U\le1$, $p=V(1+U)/U$ and $q=V(1+U)$. For $V\le U$ take $(U,V)=(a,av)$, and for $U\le V$ take $(U,V)=(av,v)$. In both cases vary $z_3$ down from the boundary value $(1-V)/2$ by multiplying by $c\in[0,1]$. If $V=1$ then $w=-1$ and all values of $c$ give $z_3=0$. This covers all missed leaves as well as hits.

| Chart | $z_1$ | $z_2$ | $z_3$ | Denominator $l$ |
|---|---|---|---|---|
| 0 | $a/2+v/(1-v)$ | $a/2$ | $ca/2$ | $1-v$ |
| 1 | $(1+v(1+a))/2$ | $(1+av(1+a))/2$ | $c(1-av)/2$ | $1$ |
| 2 | $(a+1+av)/(2a)$ | $(1+v(1+av))/2$ | $c(1-v)/2$ | $a$ |

## 9. Exact verification of the scalar comparisons

We now bound $J_*$ by the corresponding $C_*$ in both domains. For $y=z/h$ use the rational majorant

$$
 V_+(y)=\frac{y(3y^4+190y^3+1030y^2+1680y+840)}{60(1+y)(2+y)(7+7y+y^2)} .
$$

It agrees with $\log(1+y)$ at zero and its derivative exceeds $1/(1+y)$ by $y^8/[20(1+y)^2(2+y)^2(7+7y+y^2)^2]$. Since $2\gamma>0$, replacing only the logarithm in the **value** of $-f_*$ gives an upper bound $\widehat J$. Keep

$$
 f_*'(z)=(3-b)z^2+2(K-1)z+\frac{2\gamma z}{h(h+z)}
$$

exact. With $l$ the chart denominator, the polynomial to be certified positive is

$$
 W=l^7\left(\prod_{i=1}^3 D(z_i)\right)(C_*-\widehat J),\qquad
 D(z)=(h+z)(2h+z)(7h^2+7hz+z^2).
$$

The clearing factors are positive at every finite point.

**S charts.** On $[0,1]^4$ in order $(a,v,u,c)$ set $l=1-v$, $x=x_0+v/l$ for $v<1$. Write $z=(x,t,r)$ as in §8. The table also records the two subdivision counts.

| Chart | $x_0$ | $t$ | $r$ | Adaptive | Cyclic |
|---|---|---|---|---:|---:|
| T0 | $a/2$ | $x_0$ | $c x_0$ | 16 | 1,922 |
| T1 | $(1+a)/2$ | $x_0$ | $c(1-x_0)$ | 129 | 2,240 |
| R0 | $a/2$ | $c x_0$ | $x_0$ | 17 | 1,922 |
| R1 | $(1+a)/2$ | $c(1-x_0)$ | $x_0$ | 177 | 2,824 |

Indeed $x_0=\max(t,r)$ and the smaller coordinate ranges from zero to $\min(x_0,1-x_0)$. This covers every S state in the enlarged test, including the ties.

**Degrees and infinite faces.** After clearing its own denominator, a scalar summand has total degree at most seven in $(z_i,d_i)$. The other denominators bring the total to at most fifteen after linear substitution for the deficits. The degree in each eigenvalue is at most seven, and $u$ has degree at most two. In S and G chart 0 only the first eigenvalue has a denominator. Multiplication by $l^7$ clears it. In G chart 2 the same applies with $l=a$. Chart 1 needs no further factor. The primary programs expand the polynomials over the rationals and check the multidegrees before interpolation is used in the audits. All four S degrees are $(15,7,2,7)$.

As $l\to0$, $l z_1\to\kappa$ and the other eigenvalues stay bounded. Here $\kappa=1$ in the S charts and G chart 0, while $\kappa=1/2$ in G chart 2 because $az_1=(1+a+av)/2$. If $u_1$ is the fraction of total deficit assigned to coordinate 1, the limiting polynomial is

$$
 \kappa^7 D(z_2)D(z_3)\left[1-b/3-(3-b)u_1+2u_1^2\right].
$$

Here $u_1=u$ or $0$ by the edge conventions. The bracket is at least $1-b/3-(3-b)^2/8>0$ in each profile. Both finite and infinite faces are included in the check.

**G charts.** Use the three charts of §8, each with all three allocations. The degree order is again $(a,v,u,c)$.

| Chart | Degrees in $(a,v,u,c)$ | Boxes for pairs 12, 13, 23 | Positive quadratics |
|---|---|---|---:|
| 0 | $(15,7,2,7)$ | 6, 7, 3 | 16,384 |
| 1 | $(22,15,2,7)$ | 27, 5, 5 | 108,928 |
| 2 | $(14,22,2,7)$ | 1, 13, 1 | 41,400 |
| Total | | 68 | 166,712 |

### How to reproduce the finite proof

For a variable of degree $m$, replace a monomial of degree $j$ by its Bernstein coefficients $\binom ij/\binom mj$ at indices $0\le i\le m$, using zero for $i<j$. Apply this change of basis on all axes. The basis functions are nonnegative with sum one on each closed box.

- For S accept a box when every coefficient is strictly positive.
- For G keep the $u$ variable quadratic. For every remaining index the polynomial $A(1-u)^2+2Bu(1-u)+Du^2$ is positive if $A,D>0$ and either $B\ge0$ or $B^2<AD$. Require this for every index.
- Otherwise bisect at the midpoint and require both children to pass. Check the total dyadic volume of the accepted boxes against one on each initial domain.

The expansion programs use exact de Casteljau subdivision. For G, cycle through $a,v,a,v,c$, starting with $a$ at the first subdivision. A second implementation for each profile starts instead with the diagonal trace $|H|^2+\Psi_Z(-H,H)$, majorizes the value as above and interpolates over the rationals. In each coordinate of degree $m$ it uses the $m+1$ distinct points $i/(m+1)$ for S and $(i+1)/(m+2)$ for G, $0\le i\le m$. The degree checks ensure uniqueness. Binomial restriction matrices give the subboxes.

For G, `gx_cert.py` and `gx_audit.py` agree on the 68 boxes and 166,712 positive quadratics, with 60,552 interpolation nodes in the audit. For S, `shifted.py` chooses the subdivision axis using second differences near a minimum coefficient. Its 339 boxes have 1,041,408 positive coefficients. The audit `shifted_audit.py` uses cyclic subdivision and 12,288 interpolation nodes. Its 8,908 boxes have 27,365,376 positive coefficients. Thus $W>0$ throughout each chart, proving (8). Both implementations for a given profile rely on the same analytic reduction to that domain.

## 10. Telescoping and physical transfer

Let $\sigma$ denote a hit or a missed leaf of the prepared tree. Summing (7) down to $\sigma$ gives an expected prefix cost at least $\Psi_0-E\Psi_\sigma$. At $\sigma$ use the frozen comparison of §8 and (8). The two terms at the stop cancel. With $F=H'-H$ the result is

$$
 B-A\ \ge\ -C_*+E\sum_{\text{after }\sigma}\operatorname{tr}[(2Z_\sigma-I)F^2].
$$

Here the sum starts with the outgoing step of the stopped node. It is empty at a miss.

**Proof of Theorem 3.** For G the definition of $\mu$ makes every summand nonnegative. Thus $B-A\ge-41/30$ for every scale. Physically,

$$
 Y\ge\ell X-C_G\ell^3,\qquad C_G=41/30 .
$$

For $X>0$ choose $\ell^2=X/(3C_G)$, obtaining $2/\sqrt{27C_G}=\sqrt{40/369}$. When $X=0$ the field $M$ of §1 vanishes, so $Y=0$.

**Proof of Theorem 4.** Write $C_S=1.253144=156643/125000$. For S each model increment killing a normal has eigenvalues $v,-v,0$. Its squared matrix is $v^2$ times a plane projector. The least trace of $Z_\sigma$ on a plane is $z_2+z_3=1$ at a hit. Thus $B-A\ge-C_S$. Applying this to $(P/t,H/t)$ for all $t>0$ gives $B\ge tA-C_St^3$, and optimization gives $B\ge c_S A^{3/2}$. The same applies directly to a physical tree with the additional column condition by §1.

For physical increments the absolute eigenvalues are $v+d,v,d$ with $v\ge d=\sigma_{\min}(F)$. In the basis beginning with a least eigenvector of $Z$, $2Z-I$ dominates $(1-2z_3)\operatorname{diag}(-1,1,1)$. Thus the covariance summand is bounded below by $-2vd\ge-\sqrt2|F|d$. We give the transfer argument [4, §7] to control the resulting error.

On each positive-mass physical edge put $D=Q+pN/\ell$. Both $D$ and $D+F=Q'+p'N/\ell$ are positive semidefinite of trace $1/\ell$. With $\mathcal W=\operatorname{tr}[(P+H/3)H^2]$, direct expansion gives

$$
 \ell^{-1}E_c d^2\le E_c\operatorname{tr}[(D+F/3)F^2]
       =C+E_c\mathcal W'-\mathcal W .
$$

For the inequality, $D+F/3$ is a convex combination of $D$ and $D+F$, and $F^2\succeq d^2 I$. For the equality, expand at fixed $P$ using $E_c F=0$, then include $P'-P$. This gives

$$
 \begin{aligned}
 E_c(\mathcal W'-\mathcal W)&= E_c\operatorname{tr}[(Q+F/3)F^2]
      +\ell^{-1}E_c[(p-p')|H'n|^2],\\
 C&=\ell^{-1}(E_c[p'|H'n|^2]-p|Hn|^2).
 \end{aligned}
$$

The last terms add to $(p/\ell)E_c|Fn|^2$, supplying the $pN/\ell$ term. Here $d$ denotes the least singular value of the increment. The root value on a whole physical copy is nonnegative since $P+H/3=(2P+Q)/3\succeq0$ there. The leaf value is $-2\operatorname{tr}(H_T^3)/3$. The auxiliary cubic split inequality below gives $E\operatorname{tr}[(H_T)_+^3]\le4B/3$ by the leaf test $(3/2)(H_T)_+$. Since $-\operatorname{tr}H_T^3\le3\operatorname{tr}[(H_T)_+^3]$ in dimension three, we obtain $E\sum d^2\le(11/3)\ell B$. This calculation is applied to each whole refined physical copy and averaged. Every model increment in the artificial prefix has $d=0$ here.

For a direct verification of the auxiliary estimate, apply §§6–7 with $K=\gamma=0$ and $b=2/3$. In the kernel argument $\mathcal A(U)=SU+US$ now contains no resolvent. From $M\Pi=0$ obtain $TS\Pi=0$ directly. The Rayleigh and second-order arguments are unchanged. Uniqueness still follows from the polynomial remainder. Equality would force $TF=0$, so $F$ would be positive semidefinite on $\ker T$ by feasibility, with strictly negative cubic contribution unless zero. After the zero-cost preparation the initial value at $H=0$ is zero. At a leaf, uniqueness and the scalar derivative give $z=(3/2)v_+$ and substitution gives $-3v_+^3/4$. Telescoping the split inequality through the complete tree yields the auxiliary estimate.

Cauchy–Schwarz and $E\sum|F|^2=A$ on the prepared tree now give $B-A\ge-C_S-\sqrt{(22/3)\ell AB}$. Substitution gives

$$
 Y\ge\ell(X-\sqrt{22XY/3})-C_S\ell^3
$$

for all $\ell>0$. Optimize when the coefficient of $\ell$ is positive. Otherwise the stated bound for $X$ is immediate. Dividing by $X>0$ gives the limiting assertion along every sequence with bounded $Y/X^{3/2}$, which suffices for a limit inferior. The physical pair inequalities extend to convergent pairs. Only the unrestricted physical estimate in Theorem 4 requires the transfer argument.

**Comparing the physical bounds.** For $R=Y/X^{3/2}$ the second estimate gives

$$
 1\le (R/c_S)^{2/3}+\sqrt{22R/3}\,X^{1/4}.
$$

Its right side increases with $R$. The implied lower bound exceeds $c_G$ exactly when

$$
 X<\left(\frac{1-(c_G/c_S)^{2/3}}{\sqrt{22c_G/3}}\right)^4
 \simeq 1.13\times10^{-7}.
$$

Convergence of $X,Y$ suffices to pass the pair inequality to limits. For instance, weak convergence of the spectral probabilities on $[0,1]$ with $f_j\to f\in(0,1)$ gives convergence of both moments. The ratio conclusion uses the estimates before taking $X$ to zero.

## 11. Limits of the two scalar comparisons

The gap between $c_S$ and the example is about $0.041$. One might try to close it by tuning the potential. We show that only a small change is possible within either **full** scalar comparison. The restrictions below concern maximizing $J_*$ over the enlarged domains of §8. A tree might reach only a smaller set.

In the potential allow arbitrary real $K,b$ and replace the logarithmic term by a finite sum

$$
 2\sum_j\gamma_j\{\log(1+z/h_j)-z/h_j\},\qquad \gamma_j\ge0,\quad h_j>0 .
$$

### Two points for S

**Obstruction.** If $J_*\le C$ throughout the two simplex edges on the full hit domain of §8, then $C>401/320=1.253125$, even with arbitrary real $K,b$ and any such finite sum. In particular this test cannot reach $5/4$.

Take two points with spectra $(x,t,1-t)$ and deficits $(d,1+x-d,0)$. All decimals below are exact.

| Point | $x$ | $t$ | $d$ |
|---|---:|---:|---:|
| 1 | 1.472 | 0.143 | $3606910208572/15281834463975$ |
| 2 | 0.770 | 0.609 | 0.786 |

Write $\langle g\rangle$ for the sum of $g(z_i,d_i)$ over each triple, averaged with weights $459949871/1024910958$ and its complement. Direct substitution gives

$$
 \langle 2zd-z^2\rangle=\langle z^3/3-z^2d\rangle=0,\qquad
 C_0=\langle -z^3+z^2+(3z^2-2z)d+(1-2z)d^2\rangle>401/320 .
$$

The first two cancellations remove $K,b$. Since $\sum_i d_i=\sum_i z_i$, the average of $J_*$ becomes $C_0+2\sum_j\gamma_j L(1/h_j)$, with

$$
 L(y)=\left\langle \log(1+zy)-\frac{dy}{1+zy}\right\rangle .
$$

We prove $L(y)\ge0$ for $y\ge0$. Multiply $L'(y)=\langle z/(1+zy)-d/(1+zy)^2\rangle$ by the product of the six squared denominators. Its numerator has signs $0,0,0,+,-,-,-,+,+,+,+,+$ in ascending order. It is negative at $p=0.604176255$ and positive at $q=0.604176256$. Descartes' rule gives exactly two positive roots, the larger in $(p,q)$. The only candidates for a minimum of $L$ are zero and this larger root. Throughout $[p,q]$, with $s=zp/(2+zp)$, the positive series for $\log(1+zp)=2\operatorname{arctanh}s$ yields

$$
 L(y)\ \ge\ \left\langle 2\sum_{j=0}^{11}\frac{s^{2j+1}}{2j+1}-\frac{dq}{1+zq}\right\rangle>10^{-8}.
$$

Since $L(0)=0$, the obstruction follows. `obstruction.py` verifies all finite substitutions in rational arithmetic. These points need only belong to the relaxation used in §8. They are not asserted to be realizable stopping states.

Consequently the coefficient from this full test is strictly less than $\sqrt{1280/10827}=0.34383566\ldots$.

### Four points for G

Take $z=(T,1/2,1/2)$ and $d=(T+1)(2,1,0)/3$ as $T$ increases. The cubic coefficient is $(1-3b)/9$, forcing $b\ge1/3$ for any finite uniform bound. Use the four weighted points specified below, writing $c_0$ for their weighted constant term as in the S calculation. At these points the coefficient of $K$ vanishes, the coefficient $\beta$ of $b$ is positive and the weighted score is

$$
 c_0+\beta b+2\sum_j\gamma_j L(1/h_j),\qquad
 L(y)=\left\langle\log(1+zy)-\frac{dy}{1+zy}\right\rangle .
$$

As before the angle brackets sum coordinates and average triples, this time with the four weights below. All four lie on the stopping surface and on simplex edges. After clearing all twelve squared denominators, the numerator of $L'$ has ascending signs $00++++++-----+++++++++++$. It is negative at $p=1.213544363$ and positive at $q=1.213544364$. It is positive just to the right of zero. Descartes' rule therefore gives exactly two positive roots. Only zero and the larger root can minimize $L$ on $[0,\infty)$. On $[p,q]$, replace the logarithm by the first twenty positive terms of $2\operatorname{arctanh}(zp/(2+zp))$ and the subtracted term by $dq/(1+zq)$. The exact weighted lower bound exceeds $3\times10^{-8}$. Since $L(0)=0$, every term has nonnegative weighted contribution.

Consequently $C\ge c_0+\beta/3=1.36585079349268\ldots$ and this method can yield a coefficient of at most $0.329341518771$. Less than $0.00009832$ remains above $c_G$ within this test. A different stopping rule, a smaller proved domain or a different comparison could evade the restriction. There is no corresponding upper bound here on the true physical optimum.

For completeness take the rows below in order, giving the first two deficits and setting $d_3=\sum_i z_i-d_1-d_2$.

| Row | $z_1$ | $z_2$ | $z_3$ | $d_1$ | $d_2$ |
|---|---:|---:|---:|---:|---:|
| 1 | 1.2219 | 1.2219 | 0.13905 | 0 | 0 |
| 2 | 1.6931 | 0.8722 | $16928909/78265000$ | $518566434357/782650000000$ | 0 |
| 3 | 0.7317 | 0.7317 | 0.38415 | 0.923775 | 0.923775 |
| 4 | 0.7313 | 0.7313 | 0.38435 | 0.923475 | 0.923475 |

Use weights

$$
 w_1=\frac{30544588949821850787743}{84029206178867895000000},\quad
 w_2=\frac{285091}{5000000},\quad w_4=\frac{581627}{10000000},
$$

and $w_3=1-w_1-w_2-w_4$. All decimals in this table are exact. The entries correspond to `points` and `W` in `certificates/gx_obstruction.py`. Each spectrum in that list satisfies $p\ge q>0$ and $pq+w(p+q)=0$ in §8, so the diagonal restriction is singular positive semidefinite and all three pair sums are positive. The script checks these equalities, the edge conditions, weight normalization, derivative signs and the final rational inequality. These finite witnesses place no ceiling on a proof using a different domain or a different comparison.

## 12. Scope and related results

**Preserving an eigenvector column.** Supplement A proves $B-LA\ge-L^3$ for $L>0$ under two conditions. Normalize $P,H$ by $L$ and mark exactly one node on each path. At each mark let $Z$ denote the maximizer of the cubic potential of [4] with $s=k=1$ and let $r_1\ge r_2\ge r_3$ be its eigenvalues. Require $r_1+r_2\le1$. Also require a unit eigenvector $v$ of $T=Z-H$ at that mark such that $H'v=Hv$ on every edge of the subtree below it. This same $v$ must work throughout that subtree. Different marks may use different eigenvectors. A staircase and an auxiliary mixture give sharpness even for $H_0=0$. These conditions leave the full fixed-frame problem open.

There is also an obstruction to a natural proof strategy. In diagonal coordinates set $a=I-P/2$, $z=a-H$ and use $F$ from (4). Suppose a global subsolution has the form

$$
 F-\tfrac13\operatorname{tr}(I+H)^3+U(z)
$$

with an arbitrary finite function $U$ of the three entries of $z$ alone, satisfying the split inequality and bounded above by $-|H|^2$ at leaves. Its value at $P=2I,H=0$ is at most $-4/3$. Thus this form cannot certify the conjectured value $-1$ there.

Indeed the expression is $W(a,H)+U(z)-\tfrac23\sum z_i^3$ by expansion. A coat leaves $H$ fixed and cancels its cost against the change of $F$, so $U$ cannot decrease along feasible positive coordinate steps in $z$. For $s\ge0$, $h>0$, $s+h\le2$, drift from $s e_i$ to $s e_i+h e_j$ using $a_i=0,a_j=-h,a_k=s+h$ initially, where $k$ is the remaining axis. The budget entries are $2-a_l-z_l$ in each position $l$. The drift increases $a_j$ by $h$. Now at fixed $a=(0,0,s+h)$ in order $i,j,k$, split to $(s+h)e_i,(s+h)e_j$ in proportions $s/(s+h),h/(s+h)$. Omit a zero share at $s=0$. This step is feasible, has normal $k$, and $W$ is affine. Average over ordered pairs to get

$$
 \overline U(s+h)\ge \overline U(s)+\tfrac23[(s+h)^3-s^3-h^3],
 \qquad\overline U(s)=\tfrac13\sum_i U(se_i).
$$

Iterate on an equal mesh of $[0,2]$ and take its size to zero. This gives $\overline U(2)\ge U(0)+16/3$ without continuity of $U$. At $z=2e_i$, choose $a=(0,1,1)$ in the corresponding order. Then $H=(-2,1,1)$ and $Q=(0,1,1)$. Deterministically exhausting $Q$ costs $\operatorname{tr}(QH^2)$, forcing $U(2e_i)\le(-1+8+8)/3=5$. Hence $U(0)\le-1/3$. This argument addresses the assumed form of the proof only.

**Equal-volume periodic media.** Supplement B uses harmonic extensions of the selected fields. If every selected ball admits disjoint concentric enlargements by a common factor $\rho>1$, then with $c=(1-\rho^{-3})/3$ it gives

$$
 Y\ge cX+\frac{X^2}{g-3c}.
$$

At half fraction the simple cubic ball array has the stronger ratio floor $0.62002985$ by symmetry. A phase-exchanging isometry at half fraction independently forces $X=1/6$. These exclude specific search families. The laminate bounds here concern hierarchical laminates only.

**Changing axes on a grid.** Supplement C allows all three axes and checks every admissible step on three bounded grids. The result is a unit-scale comparison. A general tree need not lie in these grids after rescaling.

## Evidence and attribution

The accompanying replication package contains the parameters for §4, the two direct calculations of the main example, symbolic and finite checks for §5, and the exact certificates for §§9 and 11. The numerical checks of individual laminates and the auxiliary scalar examples illustrate particular steps. The proofs for trees of arbitrary depth use the analytic reductions. In particular, the Bernstein calculations do not test the moving-constraint lemma, the refinement, or the transfer estimate.

**Author and AI assistance.** Dylan Taylor chose the research direction, directed the revisions and reviewed the earlier research. AI assistance was extensive throughout question formulation, construction of examples, proof development, parameter selection, programming, verification and writing. ChatGPT and Codex assisted with these activities and the integration of Version 2. The author supplied AI-generated critiques from Claude, Gemini and Grok. Claude proposed earlier oblique parameters, the finite small-angle example, the G parameters and the four points used in §11. Gemini drew attention to zero selected mass, coverage checks and the distinction between numerical tests and analytic reductions. Grok emphasized the additional normal-column hypothesis in the physical construction. The revised exact checks use these suggestions. The external AI reports concerned earlier drafts. These checks do not constitute specialist peer review or formal proof verification. No claim of literature priority is made.

**Funding and competing interests.** Dylan Taylor reports no funding for this work and no conflicts of interest.

**Version and availability.** This paper revises the anonymous [Version 1 on AIRR](https://airr.science/papers/ARR-2026-2QKMHWYAZA9Q0SQG/versions/v1/). The [GitHub repository](https://github.com/DTaylor2027/spectral-variance-laminates) contains the manuscript and proof supplements. The Harvard Dataverse identifier [10.7910/DVN/GMCAUS](https://doi.org/10.7910/DVN/GMCAUS) is reserved for the replication dataset. The new text of Version 2 is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Material released under CC0 in Version 1 remains under CC0. The complete replication package is dedicated to the public domain under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).

## References

1. K. Golden and G. Papanicolaou (1983). [Bounds for effective parameters of heterogeneous media by analytic continuation](https://www2.math.utah.edu/~golden/docs/publications/Golden_Papanicolaou_CMP_1983.pdf). *Communications in Mathematical Physics* 90, 473–491.
2. G. W. Milton (2002). *The Theory of Composites*. Cambridge University Press. Chapters [9](https://www.cambridge.org/core/books/abs/theory-of-composites/laminate-materials/3706B388DD0FFB7FBE46C03CF645664A) and [18](https://www.cambridge.org/core/books/abs/theory-of-composites/analytic-properties/89CCB16107D00EE505E762792AC86C3C).
3. G. W. Milton (2021). [Some open problems in the theory of composites](https://doi.org/10.1098/rsta.2020.0115). *Philosophical Transactions of the Royal Society A* 379, 20200115.
4. D. Taylor (2026). *Spectral variance in three-dimensional hierarchical laminates*. Comparison supplement to Version 2, §§1–8 and appendix. The text accompanies the paper as `comparison.md`. The replication package includes the programs in `background/`.
5. P. Bogdan (2026). *On fourteen problems in the theory of composites*. arXiv 2611.29402. [Version 1, §4](https://arxiv.org/abs/2611.29402v1) and [version 2, Problem 4](https://arxiv.org/abs/2611.29402v2).

## Supplement A. A sharp comparison for continuations that preserve one column

### A.1. Statement

Use the finite model of [4] with arbitrary normals. Choose a scale $L>0$ and divide $P,H$ by $L$ throughout the following conditions. Put $Q=P+H$, $U=I-P/2$ and let $Z$ maximize the potential of [4, §2] with both parameters equal to one. The earlier text [4] supplies its split and uniqueness lemmas. Thus $S=Z-U$ and $T=Z-H$ are positive semidefinite. Denote the ordered eigenvalues of $Z$ by $r_1\ge r_2\ge r_3$.

Suppose there is a set of nodes meeting each root-to-leaf path exactly once. At each of these nodes require

1. $r_1+r_2\le1$.
2. Some unit eigenvector $v$ of $T$ has $H'v=Hv$ on **every** edge in the subtree starting there. The vector may depend on the node.

Then, in original units,

$$
 B-LA\ge-L^3.
$$

At $A>0$, if the conditions hold for $L=\sqrt{A/3}$, this gives

$$
 B\ge\frac{2}{3\sqrt3} A^{3/2}.
$$

Both constants are sharp within the stated classes, even in one fixed frame with $H_0=0$.

In the fixed frame the entries of $Z$ are $R_i=\max(0,1-P_i/2,H_i)$ by the commuting scalar maximization and uniqueness in [4, §2]. Thus any one component of $H$ can be frozen, and the first condition asks that all pair sums of the $R_i$ be at most one. The initial part of a tree can use all three axes. After the marked node the budget of the frozen coordinate need never be exhausted before fluctuations begin.

### A.2. Conditional comparison

Work at unit scale. Fix a candidate column $v$ and compress $Q$ to $v^\perp$, writing $M$ for the resulting two-dimensional matrix and $s=\operatorname{tr}M$. Define $\lambda=1+v^\top Hv$, $G(t)=t_+^3/3$ and

$$
 F=\operatorname{tr}[(Q-I)H^2],\qquad
 D=G(\lambda)-\operatorname{tr}G(\lambda I_2-M)+G(\lambda-s).
$$

Whenever the column is preserved below a node, the conditional remaining $B-A$ is at least $F-D$. We prove this for positive semidefinite budgets and arbitrary cross entries. If the increment $E=H'-H$ is ever nonzero at a split, then $Ev=En=0$ and $E$ is symmetric and trace free. Hence $n$ is parallel to $v$. At such a split $E^2=\alpha^2(I-vv^\top)$ and $M'=M+E|_{v^\perp}$, with $s$ fixed. Expanding $F$, using conditional centering, $E^3$ of trace zero and $En=0$, gives

$$
 C+\mathbb E_c F'-F=(s-2\lambda)\mathbb E_c\alpha^2 .
$$

Indeed the quadratic contribution is $\operatorname{tr}[(Q-I+2H)E^2]$ and the $\xi$ term cancels the cost. By $G(t)=t^3/3+G(-t)$, the change in $D$ in expectation is the same right side minus the Jensen gap of $\operatorname{tr}G(M-\lambda I_2)$, which is nonnegative by convexity of the spectral trace.

For a split with $E=0$ in every child, $C+\mathbb E_c F'=F$. The change of $M$ lies on a rank-one line along a compressed projector. $D$ increases in the positive semidefinite order, since its partial derivative in either eigenvalue $x$ is $(\lambda-x)_+^2-(\lambda-s)_+^2\ge0$. It is concave on each such line. For $s\ge\lambda$ use convexity of the spectral trace. For $s<\lambda$ and unit direction $uu^\top$ its second derivative is $2(u^\top Mu-s)\le0$, with first derivatives matching at the join. This yields $\mathbb E_c D'\le D$. The terminal value of $F-D$ is $-|H|^2$. Induction proves the comparison.

### A.3. Matching the two estimates

Write $\mathcal V$ for the unshifted potential of [4, §2] at the chosen parameters. The prefix subsolution is $W=\mathcal V-1$. At a marked node we claim $F-D\ge W$. Put $J=I+H$. Expanding the trace polynomial using $U=Z-S$ gives

$$
 3(F-W)=\operatorname{tr}(J^3-2T^3+6ST^2).
$$

Here $J\succeq0$, since $T\preceq(\operatorname{tr}Z)I\preceq I+Z$ by trace freeness and the pair condition.

Use an eigenbasis of $T$ with first vector $v$ and diagonal entries $(x,y,z)$. Let $a_i=Z_{ii}$, $s_i=S_{ii}$ and

$$
 d=1-a_1-a_2,\qquad e=1-a_1-a_3,\qquad f=1-a_2-a_3.
$$

All three are nonnegative because the trace on any plane is at most $r_1+r_2$. The diagonal of $J$ is $(y+z+f,x+z+e,x+y+d)$, since $x+y+z=\sum a_i$. Also $Q=2I-Z-T+2S$. Thus $\lambda=y+z+f$, the two diagonal entries of $\lambda I_2-M$ are $y-x-d-2s_2$ and $z-x-e-2s_3$, and $\lambda-s=-2x-d-e-f-2s_2-2s_3\le0$.

For a convex scalar function the trace is at least the sum over diagonal entries by scalar Jensen in an eigenbasis. Use this for the cube on $J\succeq0$ and for the positive-part cube on $\lambda I_2-M$. The term $6s_2y^2$ absorbs the loss from subtracting $2s_2$ inside $(y-x-d)_+^3$, since the derivative there is at most $3y^2$. The third coordinate works identically. Dropping $6s_1x^2\ge0$ gives

$$
 3(F-W-D)\ge g(x,y,d)+g(x,z,e),
\quad
 g(x,y,d)=(x+y+d)^3+(y-x-d)_+^3-2y^3-x^3.
$$

This expression increases in $d\ge0$. At $d=0$ it equals $x^2(6y-x)$ if $y\ge x$, and $y(3x^2+3xy-y^2)$ otherwise. Both are nonnegative. No simultaneous diagonalization of $Q,H,Z$ was needed.

Telescope $W$ down to the marked nodes and use $F-D$ below each. At the scalar root $W\ge-1$ by [4, §2]. This proves $B-A\ge-1$ at unit scale. Rescaling gives the assertion.

### A.4. Sharpness and a limitation

Use the staircase from the appendix to [4] at $L=n$, starting at $P=2nI,H=0$. Mark the start of its two-axis finish. In unscaled units $a=(n-t,t,t)$ and $H=a-(n+t)e_i$, so $R=a/n$ and the largest pair sums to one. The exhausted column is fixed throughout the finish, including preliminary coats. This gives $A=3n(n-1)$ and $B=n(n-1)(2n-1)$, hence $B-nA=-n^3+n$.

For the optimized-scale assertion, ensure $A=3n^2$ exactly by a split between two identical copies of the starting state with different continuations. Give weight $p=3/(5n+3)$ to an auxiliary branch, marked immediately. There $R=0$. Split equally along the first axis at unchanged $P$ into $H=(0,\pm2n,\mp2n)$, then exhaust the budgets deterministically. The first column stays fixed. The auxiliary pair is $(8n^2,16n^3)$. Use the staircase on the other branch. The mixed pair has $A=3n^2$ and $B/n^3\to2$, as required.

The condition is substantive. For example start from $P=2I,H=0$ and deterministically reduce to $P=I$. Split along axis one into $H=(0,\pm1/2,\mp1/2)$, then along axis two by adding $(\pm1/4,0,\mp1/4)$, keeping $P$ fixed, and exhaust all budgets. We have $A=5/8$ and $L=\sqrt{5/24}<1/2$. The root and drift steps cannot be marked because the two changes have no common kernel. Every state after the first split on the branch with second entry $1/2$ has largest $H$ entry at least $1/2$, excluding marking. All budgets remain feasible. Thus the theorem does not settle the unrestricted fixed-frame problem.

## Supplement B. A geometric exclusion test for periodic ball arrays

**Result.** Consider a three-dimensional periodic medium in which the selected phase consists of a finite number of open balls per cell. Suppose the balls, including all periodic copies, have disjoint interiors even when every radius is multiplied by $\rho>1$. The boundary of an enlarged ball may touch another enlarged ball. For $0<f<1$ and $g=1-f$ let

$$
 c_d=\frac{d}{2d+1}(1-\rho^{-2d-1}), \qquad c=c_1 .
$$

With the normalization of §1, this geometry satisfies

$$
 X>0,\qquad Y\ \ge\ cX+\frac{X^2}{g-3c},\qquad
 \frac{Y}{X^{3/2}}\ \ge\ 2\sqrt{\frac c{g-3c}}. \tag{B1}
$$

For the simple cubic array with one ball per unit cell, $c$ in the *linear term* may be replaced by $c_3$. The denominator stays $g-3c$.

At volume fraction $1/2$ the ball of radius $(3/(8\pi))^{1/3}$ has an enlarged radius $1/2$ for $\rho=(\pi/3)^{1/3}$. Signed coordinate permutations make its effective tensor isotropic at every positive contrast. The ratio floor in (B1) is **above 0.36344832** for any equal-volume array admitting this enlargement and **above 0.62002985** for the simple cubic array. Thus these cells cannot give $45Y^2<4X^3$. The stronger cubic estimate even exceeds the staircase benchmark $2/(3\sqrt3)$. §B.3 gives a necessary condition on general inclusion geometries for a small-shift sequence. §B.5 rules out a second test using two finite contrasts for the stated ball arrays.

These are continuum exclusions for the stated geometries. They leave other periodic cells open. No novelty or optimality claim is made.

### B.1. Periodic fields

Use cell averages and the Frobenius inner product. Write $\chi$ for the phase indicator and $\Gamma$ for columnwise orthogonal projection onto periodic gradients of mean zero. Its symbol at nonzero frequency $k$ is $kk^\top/|k|^2$. Set

$$
 v=\chi I,\quad T=\chi\Gamma\chi,\quad W=\Gamma v=\nabla^2 u,
 \quad \Delta u=\chi-f,\quad M=\chi(W-gI/3).
$$

Here $u$ is periodic with zero mean. The trace of $M$ vanishes pointwise. By Parseval, $\|W\|^2=fg$. The volume-normalized quantities are

$$
 X=\|M\|^2/f,\qquad Y=\|\Gamma M\|^2/f .
$$

For clarity, let $\mu$ be the probability spectral measure of $T$ at $v$, normalized by $\|v\|^2=3f$. Its mean is $g/3$. The cell equation $E=I-h\Gamma(\chi E)$ for conductivity $1+h\chi$ gives $\chi E=(I+hT)^{-1}v$, so the trace response divided by three is

$$
 s(1+h)=1+fh\int (1+ht)^{-1}\,d\mu(t).
$$

This identifies the trace probability of §1 by $d\nu=3t\,d\mu/g$. Since $M=(T-g/3)v$, one has $X=3\int(t-g/3)^2d\mu$ and $Y=3\int t(t-g/3)^2d\mu$, agreeing with the definitions in terms of $\nu$.

### B.2. Harmonic extension and the projection bound

Let $\mathcal H$ consist of fields supported in the selected phase whose columns on each ball are gradients of harmonic $H^1$ functions. This is closed by the Poincaré inequality after subtracting each potential's mean. It contains $v$ and is invariant under $T$. Indeed, the restriction of a projected column to the interior of a ball is a gradient whose divergence agrees there with the original divergence, which vanishes. Consequently $M\in\mathcal H$.

For $U\in\mathcal H$ expand each potential separately in solid spherical harmonics on its ball. Write $U_j$ for the column gradients of degree-$j$ potentials, omitting constants. Green's formula gives orthogonality of the gradients at different degrees and for orthogonal angular modes. The expansion converges in gradient norm. Indeed, on every smaller concentric ball it converges smoothly, and the energy sum on these balls increases to the full energy as the radii increase to the original radius.

For a ball of radius $R$, put $r=|x-x_0|/R$. Keep the mode $r^j Z_j$ on $r\le1$, with $Z_j$ a unit $L^2$ spherical harmonic. Continue it through $1<r<\rho$ by

$$
 Z_j\frac{r^{-j-1}-\rho^{-2j-1}r^j}{1-\rho^{-2j-1}}
$$

and set it to zero beyond. The traces match. Green's formula gives interior energy $Rj$ and annular energy $R(j+1+j\rho^{-2j-1})/(1-\rho^{-2j-1})$. The total is $1/c_j$ times the interior energy. This calculation uses unnormalized integrals, whose common volume factor cancels.

Sum the continued gradients of each degree over all balls and columns, obtaining $G_j$. Periodic continuation gives a mean-zero gradient field. Zero outer traces permit extension by zero also when collars touch. Different degrees remain orthogonal, $\langle U,G_j\rangle=\|U_j\|^2$ and $\|G_j\|^2=\|U_j\|^2/c_j$. Bessel's inequality for these gradients yields

$$
 \|\Gamma U\|^2\ge\sum_{j\ge1} c_j\|U_j\|^2\ge c\|U\|^2. \tag{B2}
$$

Both factors defining $c_j$ increase with $j$. Finite partial sums suffice before passing to the limit. On the invariant subspace $\mathcal H$, (B2) bounds $T$ below by $cI$. In particular $\mu$ is supported on $[c,1]$.

Apply (B2) to $U=M-av$ for arbitrary real $a$. Trace-freeness gives $\langle M,v\rangle=0$, while $\langle \Gamma M,W\rangle=\langle M,Tv\rangle=fX$. Dividing by $f$ gives

$$
 Y-2aX+ga^2\ge c(X+3a^2).
$$

The enlarged volume fraction $\rho^3 f$ is strictly below one, since finitely many disjoint round balls per period leave an open gap adjacent to a boundary point away from tangencies. Thus $g-3c=\rho^{-3}-f>0$. Take $a=X/(g-3c)$ and minimize $c/\sqrt X+\sqrt X/(g-3c)$ to get (B1).

For the simple cubic array, place the origin at a ball center. Inside, $u-g|x|^2/6$ is harmonic and invariant under signed permutations. Its Taylor expansion contains no terms of degrees one through three. Odd terms vanish by inversion, and an invariant quadratic is a multiple of $|x|^2$, hence zero if harmonic. Differentiating once gives the column potentials of $M$ with degrees at least three. In (B2) the $-av$ part is degree one. The lower bound therefore improves to $c_3 X+3ca^2$.

### B.3. A necessary geometric condition beyond balls

For a selected open region $\Omega$, suppose the coordinate functions admit single-valued potentials on each component, meaning that each constant coordinate vector is the gradient of a function there. This holds for disconnected inclusions that lift to bounded domains without winding around a period. Suppose also that every gradient of a harmonic potential on $\Omega$ with finite energy has an extension $G=\nabla\varphi$ from a single-valued periodic potential $\varphi\in H^1(\mathbb T^3)$, with total squared norm at most $L$ times the interior squared norm. This extension must agree on $\Omega$ and have zero cell mean, so $\Gamma G=G$. A periodic field containing a nonzero constant gradient from an affine potential is excluded. One sufficient condition is an $H^1$ extension bound after subtracting the componentwise means and applying a Poincaré bound. Both constants must be uniform for this sufficient condition to give a uniform $L$ along a sequence.

In this case the columns of $U=M-av$ on $\Omega$ are harmonic gradients. For each, take such an extension to form a periodic gradient field $G$. Then

$$
 \|U\|^2=\langle U,G\rangle=\langle\Gamma U,G\rangle
 \le\|\Gamma U\|\sqrt{L}\,\|U\|.
$$

The quadratic argument from §B.2 applies with $c=1/L$. Necessarily $g\ge3c$ by taking $U=v$. If $g=3c$, the inequality for all $a$ forces $X=0$. For $X>0$, both inequalities in (B1) therefore hold with this $c$. No positivity statement for $X$ itself is asserted for general regions.

In particular, a violation of $45Y^2\ge4X^3$ requires **every admissible extension factor to satisfy $L>48/g$**, hence $L>96$ at equal volume. More generally if $0<X$ and $Y/X^{3/2}\le R_0$, then $L\ge1/(R_0\sqrt X)$. A bounded-ratio sequence with $X\to0$ cannot retain a uniform extension bound. For the balls in §B.2 the explicit extension has factor $1/c_1$. Thus every admissible enlargement satisfies

$$
 \rho\le (1-3R_0\sqrt X)^{-1/3}=1+O(\sqrt X)
$$

when $3R_0\sqrt X<1$. This is a necessary degeneracy of the available collars. Losing the collars alone does not furnish a low-ratio example.

### B.4. Positivity for balls and a separate symmetry test

If $X=0$, then on one ball of radius $R$ centered at the origin, $u=g|x|^2/6$ plus an affine function. Retain that affine function outside and continue the radial part as

$$
 -f|x|^2/6-R^3/(3|x|)+R^2/2 .
$$

The value and radial derivative match on the sphere, so the difference from $u$ is weakly harmonic throughout the enlarged ball and zero in the original ball. It vanishes throughout the enlarged ball. By harmonic unique continuation the same exterior formula holds on the entire connected exterior in the periodic lift. Connectivity follows by detouring around the finitely many balls met by a bounded segment using their disjoint collars. Along lattice translates of any exterior point the quadratic term tends to minus infinity, contradicting periodicity. Thus $X>0$.

A separate exclusion applies when $f=1/2$ and a torus isometry exchanges the phases. The field $W-(\chi-f)I/3$ has squared norm $2fg/3$ by Parseval. Under the exchange it changes sign up to orthogonal conjugation, giving equal contributions from the two phases. Hence $X=1/6$, and $Y\ge X^2/g$ gives a ratio at least $\sqrt{2/3}$. This argument requires no ball geometry.

### B.5. Two-contrast exclusion

At $f=1/2$ take Bogdan's two-contrast score [5, version 1, §4]

$$
 S=\frac{(841/25)s(25)+10201s(1/25)}{16900},\quad
 C_0=\frac{4321}{16250},\quad G=\frac{576}{25},\quad
 \kappa=\frac{82944}{8125}.
$$

Put $Q(t)=1+Gt(1-t)$ and $h_0(t)=t(t-1/5)^2/Q(t)$. Substituting the trace formula and using $\int t\,d\mu=1/6$ gives $C_0-S=\kappa\int h_0\,d\mu$. Indeed the pointwise excess over $\kappa h_0$ is $(144/325)(t-1/6)$.

At $w=43/250$, write the tangent to $h_0$ as $a+bt$. Clearing denominators gives

$$
 Q(t)(h_0(t)-a-bt)=(1+bG)(t-w)^2(t-r),
 \qquad r=\frac{61425875}{4250365921}<\frac3{200}.
$$

Here $1+bG>0$. For $\rho\ge(\pi/3)^{1/3}$ we have $c>3/200$. By (B2) the tangent is a lower bound on the whole support. Hence

$$
 C_0-S\ge\kappa(a+b/6)=\frac{2000244371328}{4544829367261625}
 >0.00044011429,\qquad S<0.265467579.
$$

This is below the numerical comparison value $863823/3250000$. We use this number as a reference only. No independent extremal property of that value is assumed or proved here. No slab-mean condition is used.

### B.6. Verification

Run `python3 check_periodic.py` with the standard library. The replication log records the output. The checker uses rational bounds on $\pi$ and the cube root, 400 single-mode examples, and polynomial identity checks for §B.5. The continuum statements rest on the analytic argument above. No pixel grid or finite contrast simulation is used.

## Supplement C. A fixed-frame comparison on three bounded grids

### C.1. Statement and scope

The normal may change at every step in the fixed-frame model of §§1–3. We certify a comparison for trees of arbitrary finite depth under a restriction on the states visited before a final continuation.

Identify diagonal matrices with triples in one fixed orthonormal frame. Write $Q=P+H\ge0$ componentwise, with $\sum_i H_i=0$. At a unary or binary step along axis $k$, only $P_k$ may change, $H'_k=H_k$, $\mathbb E_c H'=H$ and $\Delta=P_k-\mathbb E_c P'_k\ge0$. Here $\mathbb E_c$ averages over the children. The cost is $C=\Delta H_k^2$. Leaves have $Q=0$. Write $A=\mathbb E|H_T|^2$ and $B=\mathbb E\sum C$, with $T$ the leaf. Subscripts on $A_c,B_c$ denote conditional totals from the current node, excluding the cost of reaching it.

**Proposition C.1.** Choose one $d\in\{4,5,6\}$ for the tree. Suppose $P_0$ is scalar and every state up to and including any exit node lies in

$$
p=dP\in\{-d,\ldots,2d\}^3,\qquad
q=dQ\in\mathbb Z_{\ge0}^3,\qquad \sum_i q_i=\sum_i p_i.
$$

At any such state one may leave the grid for a continuation that keeps one chosen coordinate of $H$ constant on every later edge of that subtree. The coordinate can depend on the exit state. The resulting tree satisfies

$$ B-A\ge-1. $$

No hypothesis $H_0=0$ is needed. For $A>0$, if division of the states by $\sqrt{A/3}$ gives a tree satisfying these hypotheses, homogeneity gives $B\ge 2A^{3/2}/(3\sqrt3)$. This rescaling condition matters. Arbitrary real states need not lie on any of these grids after normalization. The unrestricted fixed-frame problem remains open.

### C.2. Boundary values and induction

Put $F=\sum_i(Q_i-1)H_i^2$ and $g(x)=(x_+)^3/3$. For an exit preserving $H_k$ let $i,j$ be the other two indices, $x=Q_i$, $y=Q_j$ and $\lambda=1+H_k$. The conditional estimate of Supplement A gives

$$
 B_c-A_c\ge F-D_k,\qquad
 D_k=g(\lambda)-g(\lambda-x)-g(\lambda-y)+g(\lambda-x-y).
$$

Here only the preserved-column estimate is needed. In the diagonal case it follows directly. If $H$ fluctuates, the normal must be $k$ and the transverse changes of $Q$ and $H$ are $(a,-a)$ with $\mathbb E_c a=0$. Expansion gives
$C+\mathbb E_c F'-F=(x+y-2\lambda)\mathbb E_c a^2$.
Using $g(z)=z^3/3+g(-z)$ gives the same increment for $\mathbb E_c D'_k-D_k$ less the nonnegative Jensen gap of $g(x-\lambda)+g(y-\lambda)$. If $H$ stays fixed, then $C+\mathbb E_c F'=F$. At most one of $x,y$ changes and its mean cannot increase. In either argument $D_k$ is increasing and concave separately, since its derivative in $x$ is $(\lambda-x)_+^2-(\lambda-x-y)_+^2$, nonnegative and nonincreasing. Thus $F-D_k\le C+\mathbb E_c(F'-D'_k)$ in both cases. At a leaf $D_k=0$ and $F=-|H|^2$, proving the estimate by induction.

An integer table $U(p,q)$ bounds $12d^3[F-(B_c-A_c)]$ from above. Equivalently define

$$
 L(p,q)=12\sum_i(q_i-d)(q_i-p_i)^2-U(p,q).
$$

It suffices to verify three conditions.

1. At every state $U\ge12d^3\max_k D_k$, and at $q=0$ the table equals zero.
2. For every admissible grid step, $L\le12d^3C+\mathbb E_c L'$.
3. At every scalar $p$, $L\ge-12d^3$.

The first condition handles leaves and off-grid continuations. The second propagates $12d^3(B_c-A_c)\ge L$ towards the root. The third proves Proposition C.1. This induction requires neither attainability of table entries nor a depth bound.

### C.3. Exhausting the step inequalities

Fix $k,p_i,p_j,h=q_k-p_k$. Set $s=p_i+p_j-h$, $t=q_i$, $q_j=s-t$ and $r=q_k$. Every remaining state on this slice is given by

$$
0\le t\le s,\qquad \max(0,h-d)\le r\le h+2d,\qquad p_k=r-h.
$$

The integer coordinates satisfy $\mathbb E_c t'=t$ and $\mathbb E_c r'\le r$, with no further restrictions on the shares. The scaled cost is $12d^3 C=12h^2(r-\mathbb E_c r')$. The following tests suffice, where $L(t,r)$ denotes the table on this slice.

- **Deterministic decreases.** For $u<r$, check $L(t,r)\le L(t,u)+12h^2(r-u)$.
- **Vertical chords.** For $u<r<v$, check $(v-u)L(t,r)\le(v-r)L(t,u)+(r-u)L(t,v)$. When both children have transverse entry $t$, the right side of the cost comparison is affine in the child probability. The endpoints of its feasible interval are deterministic choices or a chord with mean exactly $r$. Equal child states and zero changes add only trivial inequalities.
- **Distinct transverse entries.** Order the children as $(l,u),(m,v)$ with $l<t<m$. Write $a=m-t$, $b=t-l$, $w=m-l$. The shares are $a/w,b/w$. At every parent $r$ with $wr\ge au+bv$, check
  $$
  wL(t,r)\le aL(l,u)+bL(m,v)+12h^2(wr-au-bv).
  $$
  This includes horizontal chords $u=v$ and mixed chords $u\ne v$.

These cases cover real child probabilities, including those that are not multiples of the mesh size.

### C.4. Construction and independent verification

The generator initializes $U=12d^3\max_k D_k$. Expanding $F$ across a step as in §3 gives the equivalent update inequality

$$
 U(t,r)\ge\mathbb E_c U(t',r')-12[s-2(d+h)]\mathbb E_c(t'-t)^2.
$$

Subtracting $12[s-2(d+h)]t^2$ from $U$ reduces the tests to domination of averages. The generator uses simultaneous permutations of $(p_i,q_i)$, checks only the least feasible integral parent for each transverse chord, and propagates increases in $r$. Each fractional update is rounded up. The reported sweep counts include the first sweep that changes nothing.

The separate verifier reads the completed table through a value lookup. It enumerates **all three axes**, all ordered transverse entries and every feasible integral parent. It reconstructs $L$ and tests the direct cost inequalities of C.3 without the quadratic shift, ceiling rule or permutation reduction. It also checks the exit, leaf and scalar-root conditions. The two routines share the table lookup and mathematical model. The verification does not require the update algorithm to converge on other meshes.

| $d$ | States | Scalar roots | Sweeps | Deterministic decreases | Vertical chords | Distinct transverse entries |
|---|---:|---:|---:|---:|---:|---:|
| 4 | 105,651 | 1,089 | 8 | 1,182,636 | 3,244,956 | 123,633,507 |
| 5 | 289,748 | 1,991 | 9 | 4,067,148 | 14,231,652 | 799,256,730 |
| 6 | 670,396 | 3,289 | 12 | 11,316,609 | 48,148,641 | 3,746,223,405 |

The state and root columns count each ordered state once. The final three columns sum over all axes, counting each binary choice once in the indicated endpoint order. All **4,751,305,284** step inequalities passed. The arithmetic is integral. On these grids $|h|\le24$, $s,r\le36$ and $0\le U<10^9$ is checked. The scaled costs and weighted sums fit comfortably in signed 64-bit integers.

### C.5. Staircase exits and negative controls

At a small-coordinate exit of §2 set $t=j/d$, $1\le j\le\lfloor d/2\rfloor$, $a=(t,t,1-t)$, $P=2(I-a)$ and $H=(t,-1,1-t)$. At each of these seven mesh cases the table gives exactly

$$
 L/(12d^3)=F-\max_k D_k=W(a,H)
 =-1+\operatorname{tr}\big(\tfrac23 a^3-2a^2H\big).
$$

The plane continuation of §3 preserves $H_3$ and gives $B_c-A_c=W(a,H)+(1-2t)^3/(3M^2)$ for every integer $M\ge1$. Thus the conditional infimum at these exits equals $W$ when the permitted continuations are included.

Two further runs on $d=4$ deliberately omit one family of updates. The unchanged verifier rejects both resulting tables. Removing all mixed chords produces **182,694** failed mixed inequalities. Removing vertical chords produces **31,191** failed vertical inequalities. In each case the other categories pass.

For an explicit mixed failure take $k=1$ in one-based indexing and equal shares. The parent $(p,q)=((6,-4,1),(1,1,1))$ has children $((7,-4,1),(2,0,2))$ and $((5,-4,1),(0,2,0))$. The defective table gives $2U=456$ against the required $480$ after the variance correction. A vertical failure at the same axis has parent $((7,-4,3),(2,3,1))$ and children $((6,-4,3),(1,3,1))$, $((8,-4,3),(3,3,1))$. Here $2U=1168$ against $1196$. Both examples are checked by the program.

### C.6. Reproduction

Run from the directory containing **check_frame.cpp** and **audit_frame.hpp** with assertions enabled. No input tables or third-party libraries are needed.

~~~sh
c++ -O3 -std=c++17 check_frame.cpp -o check_frame
./check_frame
~~~

For each table the three lines beginning with “Checks” report deterministic decreases, vertical chords and distinct transverse entries, in that order. Only the final two negative controls should report violations. The program exits successfully after verifying the certificates and the two expected rejections.
