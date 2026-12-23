# Spectral variance in three-dimensional hierarchical laminates

**Dylan Taylor**  
Independent Researcher · Denver, Colorado, USA  
[ORCID 0009-0002-2407-2482](https://orcid.org/0009-0002-2407-2482)

*Comparison supplement to Version 2 · 23 December 2026*

**Abstract.** Let $X$ denote the scaled shift of the spectral mean of a three-dimensional two-phase hierarchical laminate, and let $Y$ be the scaled second moment about the lower edge of the mean. We obtain $Y\ge (2/\sqrt{45})X^{3/2}$ and a lower bound of $5/(9\sqrt3)$ for the limit inferior of $Y/X^{3/2}$ as $X\to0^+$. For layer normals in a fixed orthogonal frame the latter coefficient increases to $4/\sqrt{135}$. The estimates are uniform in the volume fraction and the finite depth. We follow a matrix maximizer until its eigenvalues permit a conditional quadratic estimate on all remaining increments. The criterion for stopping depends on the allowed increments. On a fixed frame a different scalar potential uses the same criterion. Exact polynomial certificates cover the continuous boundary comparisons. The optimal constants remain open.

**Scope.** This supplement gives the earlier comparisons cited as [4] in Version 2. It uses its own theorem and equation numbering. For the stronger arbitrary-normal estimates see Theorems 3 and 4 of the main paper. All finite decimals in mathematical formulas denote exact rationals.

## 1. Results and normalization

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

**Theorem 1 (physical laminates).** For any finite tree as above, $\delta\ge0$ and

$$
 \boxed{Y\ \ge\ \frac{2}{\sqrt{45}}X^{3/2}.}
$$

Equivalently $V\ge(2/\sqrt{45})\sqrt g\,\delta^{3/2}-\delta^2$. This consequence improves on $V\ge0$ precisely for $0<\delta<4g/45$. In addition, with $C_*=36/25$ for arbitrary normals or $C_*=5/4$ for normals in one fixed orthogonal frame,

$$
 \boxed{X\ \le\ (27C_*/4)^{1/3}Y^{2/3}+\sqrt{22XY/3}.}
$$

For any sequence with $X_j>0$ and $X_j\to0$, this gives

$$
 \liminf_j\,Y_j/X_j^{3/2}\ \ge\
 \begin{cases}
 5/(9\sqrt3)=0.3207501\ldots & \text{arbitrary normals},\\
 4/\sqrt{135}=0.3442651\ldots & \text{one fixed frame}.
 \end{cases}
$$

The volume fractions $f_j\in(0,1)$ can approach either endpoint. There is no isotropy or uniform depth assumption. The inequalities in $X,Y$ persist under convergence of the pair, in particular under weak convergence of the spectral probabilities on $[0,1]$ with $f_j\to f\in(0,1)$ by continuity of the first two moments. The limiting ratio statement uses positive shifts before passing to the limit. For arbitrary normals the second inequality gives a stronger ratio bound than the first only for $0<X<X_{\rm cross}$, where $X_{\rm cross}\approx1.0703\times10^{-6}$ by §7. The appendix constructs a sequence with $Y/X^{3/2}\to 2/(3\sqrt3)$ at every fixed volume fraction. The optimal coefficients remain open.

**Theorem 2 (finite models).** With $C_*$ as above, the finite model below obeys $B\ge 2A^{3/2}/\sqrt{27C_*}$ for every admissible initial $H_0$. The corresponding coefficient applies at every physical shift when the change of $H$ annihilates the split normal on every selected edge.

The proof uses three comparisons. G gives the global physical bound. M gives the arbitrary-normal model and small-shift bounds. F applies to a fixed frame.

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

## 2. Common split inequality and the stopping line

For $k>0$ and $s\ge0$, let $U=sI-P/(2k)$ and write

$$
 \mathcal V(P,H)=\max_{Z\succeq0,\ Z\succeq U} \mathcal V_Z,\qquad
 \mathcal V_Z=k\operatorname{tr}\left[(2Z^2-2ZU-2UZ)H+2UZ^2-\frac43 Z^3\right].
$$

At a scalar root $U_0=\alpha I$, the test $Z=\max(\alpha,0)I$ gives $\mathcal V(P_0,H_0)\ge 2k\max(\alpha,0)^3\ge0$ by trace-freeness of $H_0$. We suppress the parameters $k,s$ in the notation. For a fixed test we also evaluate the same trace polynomial outside its feasible set. Our local estimate is

$$
 \mathcal V(P,H)\le C+E_c \mathcal V(P',H'). \tag{1}
$$

**Physical chord.** For physical splits the chord in $(p,J,P)$ keeps $U-pN/(2k\ell)$ fixed. For fixed $Z$, $|Jn|^2+\ell p \mathcal V_Z$ is $|(J-pZ)n|^2$ plus an affine function on this chord. Convexity of the optimized expression implies (1) after division by $p\ell$. At zero mass $J=0$. Along a chord to such an endpoint $H$ stays constant while $p\to0$, so the expression extends continuously by zero.

**Model drift and centered chord.** For model splits insert the conditional mean child $(P-dN,H)$. The deterministic decrement has cost $d|Hn|^2$ and stays feasible by convexity of the budget cone. Along $(P-tN,H)$ the derivative of $\mathcal V_Z+t|Hn|^2$ at fixed $Z$ is $|(H-Z)n|^2\ge0$. The remaining centered chord has zero cost and the objective is affine at fixed $Z$ because the increment of $H$ annihilates $n$.

**Moving constraints.** A maximizer exists and the value is continuous by the negative cubic on the positive cone and restoration of feasibility by a small scalar shift. Orient a chord so that $\dot U=D\succeq0$. At an interior point $t_*$ any maximizer $Z$ remains feasible to the left. For $\varepsilon>0$ small use $Z+\varepsilon\Pi D\Pi+\gamma_0\varepsilon^2\Pi$ to the right, with $\Pi$ the projection onto $\ker(Z-U)$ and $\gamma_0$ sufficiently large. The perturbation preserves positivity. For the constraint against $U+\varepsilon D$, the complementary block stays positive definite and the off-diagonal change is $O(\varepsilon)$, so the Schur complement proves feasibility. The zero and full kernel cases follow directly. The choice of $\gamma_0$ is local to the point $t_*$ and requires no uniform eigenvalue gap. The compression to $\ker(Z-U)$ of

$$
 \nabla_Z \mathcal V_Z=-2k[(Z-U)(Z-H)+(Z-H)(Z-U)]
$$

vanishes. Hence the optimized expression to the right is at least its value at $t_*$ plus $\varepsilon$ times the fixed-test derivative, up to $O(\varepsilon^2)$. This applies also to the physical expression with its factor $\ell p$. For a nonconstant physical fraction the orientation makes $p$ increase. A zero-mass endpoint is therefore on the left, where the scaled expression for every fixed test and its optimized value both vanish.

For the drift this gives a nonnegative lower right derivative after adding the cost. Continuity gives monotonicity, for example by adding a positive linear term and excluding a maximum before the right endpoint. For a chord, suppose the optimized excess over the line joining its endpoint values has a positive interior maximum at $t_*$. The preceding right-hand test forces the derivative $q_*$ of the fixed-test excess there to be nonpositive. By convexity of that same test back to the left endpoint $a$, the optimized excess there is at least the positive maximum minus $(t_*-a)q_*$. This contradicts zero excess at $a$. This proves (1) without a uniqueness assumption.

### Two facts about maximizing tests

Write $h_1\ge h_2\ge h_3$ for the eigenvalues of $H$ and $a=1/(2k)$. First, every maximizing test $Z$ also satisfies $Z\succeq H$. Write $S=Z-U$, $D=Z-H$. If $Dv=\lambda v$ for a unit $v$ and $\lambda<0$, the perturbation $Z+\varepsilon vv^\top$ is feasible for $\varepsilon>0$. Its derivative at zero is $-4k\lambda v^\top S v$. This is positive unless $Sv=0$. In that case the coefficient of $\varepsilon^2$ is $-2k v^\top(S+D)v=-2k\lambda>0$, also impossible.

Second, at the state $(-H,H)$ the maximizing test $W_*$ has entries $\max(0,s+ah_i,h_i)$ in an eigenbasis of $H$. To check this against noncommuting competitors, write $S=W_*-sI-aH$, $D=W_*-H$ and $L=Z-W_*$. The change from $W_*$ to $Z$ in the objective, divided by $k$, is

$$
 -4\operatorname{tr}(SDL)-2\operatorname{tr}[(S+D)L^2]
       -\tfrac43\operatorname{tr}L^3.
$$

Here $S,D$ commute, are positive semidefinite and satisfy $SDW_*=0$. Hence $\operatorname{tr}(SDL)=\operatorname{tr}(SDZ)\ge0$ when $Z\succeq0$. For a feasible test, $L+S\succeq0$ yields $\operatorname{tr}L^3\ge-\operatorname{tr}(SL^2)$. This makes the change nonpositive. The formula holds for all $k>0,s\ge0$.

### The maximizer as a continuous state variable

In addition to the split inequality we need to follow the maximizing matrix. It is unique. Write $S=Z-U$ and $D=Z-H$, both positive semidefinite at a maximum. For another feasible test $Z+L$, the directional derivative in direction $L$ is nonpositive since the feasible segment begins at the maximum. Beyond this linear term the exact objective change divided by $k$ is

$$
 -2\operatorname{tr}[(S+D)L^2]-\tfrac43\operatorname{tr} L^3
 \ \le\ -\tfrac23\operatorname{tr}(SL^2)-2\operatorname{tr}(DL^2).
$$

Here $\operatorname{tr}[(S+L)L^2]\ge0$ by feasibility. Equality of values would force $SL=DL=0$. Then $L$ is supported on $\ker S$ and is positive semidefinite there since $S+L\succeq0$. Its strictly negative cubic contribution excludes any nonzero such $L$. Local boundedness from the negative cubic and continuity of the optimized value now give continuity of $Z$ by taking subsequences. No differentiability of $Z$ is needed.

### Preparing an exterior root

For both laws we can precede the original tree by model steps that preserve $A,B$. Diagonalize $H_0$ at the scalar root in an orthonormal basis, using the given frame when one is prescribed. If necessary, average two copies related by exchanging a positive and a negative eigenvalue. Choose the shares to make the first exchanged entry zero, with normal along the unchanged axis. Average this tree with the copy exchanging its two opposite entries, keeping the zero axis fixed. Each split is a legal zero-cost centered model split with scalar $P_0$ and a common normal column of $H$. The new initial $H$ vanishes. If $H_0=0$ these steps are unnecessary.

Now enlarge the initial scalar $P$ to $rI$ by preceding this tree with deterministic decrements in the three axes at $H=0$. For $r$ sufficiently large the initial maximizing test is zero, as is the initial potential. The same is true for the scalar construction of §6. This preparation is an algebraic device. For physical data each rotated physical copy retains its original fraction, costs and scalar starting $P$. The added steps obey the model law only. All inequalities applied across the resulting tree will hold for each respective law.

### Stopping and refinement

For G and M set $k=3/2$, $s=K/3$ and let $Z$ be the maximizing matrix. Denote the ordered eigenvalues of $Z$ by $z_1\ge z_2\ge z_3$. Choose the closed stopping region according to the following table.

| Case | $K$ | $C_*$ | Stop condition |
|---|---:|---:|---|
| G | $263/100$ | $5/3$ | $\operatorname{tr}[(2Z-I)L^2]\ge0$ for all trace-free symmetric $L$ |
| M | $503/200$ | $36/25$ | $z_2+z_3\ge1$ |

The initial point lies outside either region. In F we will use M's condition with a different continuous matrix. From each unmarked node, if a positive-probability next endpoint is in the region, mark the first entry on its edge. Continuity gives a boundary point. Two exterior endpoints may be joined without insertion even if the segment meets the region. For model splits insert the mean child first and process the drift before the centered chord. A drift is subdivided by length and the costs add. A zero-selected-mass endpoint needs no mark since no selected path ends there.

For a centered model split use its path probabilities as shares $s_i$. For physical splits use raw shares. Take $0<\theta_i\le1$ as the fraction of the departing segment up to the chosen boundary point, taking $\theta_i=1$ when no insertion is needed. For physical chords interpolate $(P,p,J)$. At a point with positive mass the selected interpolation parameter is $\theta_i p_i/[(1-\theta_i)p+\theta_i p_i]$. For $p_i=0$ keep $\theta_i=1$. A segment toward that endpoint need not be tested for a crossing. The endpoint has zero selected probability and contributes through raw recombination only.

Give the intermediate nodes shares $\tilde s_i$ and recombine at node $i$ with weights $q_{ij}$ according to

$$
 \tilde s_i=\frac{s_i/\theta_i}{\sum_j s_j/\theta_j},\qquad
 q_{ij}=\theta_i\mathbf1_{i=j}+(1-\theta_i)s_j.
$$

Then $\sum_i\tilde s_i q_{ij}=s_j$. In the model the centered splits stay legal and have zero cost. Indeed the new points are convex combinations of the old endpoints on the same chord, and each recombination has the stated point as its conditional mean. All increments preserve the normal column of $H$. In a physical tree let $\tilde p_i=\sum_j q_{ij}p_j$ and $\beta_{ij}=q_{ij}p_j/\tilde p_i$ at positive mass. The selected law is conserved since $\sum_{i:\tilde p_i>0}(\tilde s_i\tilde p_i/p)\beta_{ij}=s_jp_j/p$. Direct substitution gives

$$
 \tilde Q_i=\sum_{j:p_j>0}\beta_{ij}Q_j+
 \frac{\operatorname{Var}_{q_{i\cdot}}(p_j)}{\ell\tilde p_i}N\succeq0 .
$$

**Stopping information.** The filtration is generated by the nodes visited in the refined tree. At a newly inserted stop it reveals the intermediate index $i$ and its state. The original endpoint $j$ is sampled only afterward, with probabilities $q_{ij}$ in the centered model split and $\beta_{ij}$ under the physical selected law. In particular a stop does not condition on a future endpoint.

A deterministic recombination can be omitted by identifying its node with its unique child. Use the same normal for both stages. The field increments add to $(\tilde p_i-p)N+(p_j-\tilde p_i)N=(p_j-p)N$. Thus the duplicated subtrees have the original leaf fields. The law of total variance for $Jn$ preserves the total cost. Duplicates have separate histories, so one copy can be below a stop while the other is still unmarked. Below a stop retain each copied subtree without further refinement. On an unmarked branch the procedure advances to the next original child after at most a drift and a refined split. Thus the construction terminates on every finite tree. Stop each remaining path at its leaf. Call the resulting stopping line $\sigma$.

## 3. A conditional estimate for the remaining cost

At a given node fix a symmetric matrix $R$ and keep it fixed throughout its subtree. At each split in that subtree,

$$
 C\ge 2\operatorname{tr}\!\big[R(PH-E_c P'H')\big]
      -\operatorname{tr}\!\big[R^2(Q-E_c Q')\big]. \tag{2}
$$

In the finite model, $PH-E_cP'H'=dNH$ since $NH'=NH$, and $Q-E_cQ'=dN$. The difference between the two sides is $d|(H-R)n|^2$.

For a physical split, with $J=pH$, the corresponding differences are

$$
 PH-E_cP'H'=\frac{N E_{\rm raw}[(p'-p)(J'-J)]}{p\ell},\qquad
 Q-E_c Q'=\frac{\operatorname{Var}_{\rm raw}(p')}{p\ell}N.
$$

In fact $E_{\rm raw}J'=J$ and $E_cP'H'=E_{\rm raw}(P'J')/p$. The difference in (2) is now

$$
 \frac{E_{\rm raw}|(J'-J)n-(p'-p)Rn|^2}{p\ell}\ge0.
$$

This includes children with $p'=0$ by using $J'=0$ in the raw averages.

At the given node $\eta$, write $E_\eta$ for conditional expectation, $B_\eta$ for the expected remaining cost, and $A_\eta=E_\eta|H_T|^2$. Put $Z_\eta=E_\eta(H_T-H)^2=E_\eta H_T^2-H^2$ using the martingale property. Summing (2) and using $Q_T=0$, $P_TH_T=-H_T^2$ gives

$$
 B_\eta-A_\eta\ge 2\operatorname{tr}(RQH)-\operatorname{tr}(QR^2)-|H|^2
    +\operatorname{tr}[(2R-I)Z_\eta]. \tag{3}
$$

Write $F=H'-H$ for a path increment. Expanding the square and conditioning the later increment on its parent gives

$$
 Z_\eta=E_\eta\sum F^2.
$$

Both orders of each cross term have expectation zero.

For a potential $\Psi$ satisfying the split inequality, our target at the stop is

$$
 B_\eta-A_\eta\ge \Psi(P,H)-C_*-\mathcal L_\eta . \tag{4}
$$

For G set $\mathcal L_\eta=0$. For M and F take $\mathcal L_\eta=\sqrt2 E_\eta\sum|F|\sigma_{\min}(F)$ over remaining increments, where $\sigma_{\min}$ is the least singular value. In G and M the potential is $\mathcal V$. In F it will be a sum of scalar functions. In the next sections the symbols $Z$ and $Z_\eta$ stand respectively for the maximizing test and the conditional matrix variance in (3).

### The comparison to be proved

At a boundary hit in G or M take $R=Z$ and freeze this value on the remaining subtree. Subtraction of the trace polynomials gives

$$
 \mathcal V_Z(P,H)-\mathcal V_Z(-H,H)
 =2\operatorname{tr}(ZQH)-\operatorname{tr}(QZ^2).
$$

Only the test at the actual state needs to be feasible. By (3), to obtain a bound of $\mathcal V(P,H)-C_*$ plus the covariance term it suffices to prove

$$
 |H|^2+\mathcal V_Z(-H,H)\le C_* . \tag{5}
$$

At an unmarked leaf $P=-H$, and (5) itself gives the desired comparison with zero remaining cost. We check hits in §4 and those leaves in §5.

### What the covariance costs

G gives nonnegative covariance by definition, increment by increment. For M and F write $r$ for the smallest eigenvalue of $R$. If $r\ge1/2$ the covariance is again nonnegative. Otherwise the two larger eigenvalues are at least $1-r$ at a hit. For every trace-free symmetric increment $F$ the absolute eigenvalues can be written $v+d,v,d$ with $v\ge d=\sigma_{\min}(F)\ge0$. In a basis beginning with the smallest eigenvector of $R$, $2R-I$ dominates $(1-2r)\operatorname{diag}(-1,1,1)$. The negative direction can see at most $(v+d)^2$ in $F^2$. Consequently

$$
 \operatorname{tr}[(2R-I)F^2]\ge-2vd\ge-\sqrt2\,|F|d .
$$

The last inequality uses $|F|^2\ge2v^2$. Every model increment has $d=0$ since $Fn=0$. The physical loss is estimated in §7.

## 4. The matrix boundary comparisons

In the eigenbasis of $Z$, put $T=Z-H\succeq0$, $m=\operatorname{tr}T=\operatorname{tr}Z$ and $S=2Z-I$. At $k=3/2$ the pure cubic in $Z$ cancels on expanding the left side of (5). The result is

$$
 -(K-1)\operatorname{tr}Z^2+2(K-1)\operatorname{tr}(ZT)-\operatorname{tr}(ST^2).
$$

The diagonal entries of $S$ have nonnegative pair sums in M, and also in G by testing a symmetric matrix supported on a single off-diagonal pair. Thus removing the off-diagonal entries of $T$ can only increase this expression. Their removal preserves nonnegativity and the trace. For diagonal entries $d_i\ge0$ with $\sum_i d_i=m$, we are reduced to

$$
 J=-(K-1)\sum_i(z_i^2-2z_i d_i)-\sum_i(2z_i-1)d_i^2\le C_* . \tag{6}
$$

**Case G.** The boundary here is relative to $Z\succeq0$. The minimum of $\operatorname{tr}[(2Z-I)L^2]$ over trace-free symmetric $L$ with $|L|=1$ is continuous in $Z$ by compactness. It must be zero at a first entry, even for singular $Z$. Write the ordered entries of $S$ as $x,y,w$. Nonnegativity on trace-free squares is equivalent to the pair conditions and nonnegativity of the diagonal form $x l_1^2+y l_2^2+w(l_1+l_2)^2$. Its determinant is $xy+(x+y)w$. At a boundary point we have $x\ge y\ge0$ and either $x=y=w=0$ or $x>0$ and $w=-xy/(x+y)$. Indeed, a strictly positive determinant and strictly positive pair sums give an interior point, while a vanishing smallest pair sum forces $y=w=0$ by the determinant condition. Also $w\ge-1$ since $Z\succeq0$.

The diagonal quadratic form has a nonzero null direction within the plane of zero sum. Varying $(d_i)$ along that direction keeps the trace fixed and makes (6) affine along the line. The maximum on its segment inside the simplex occurs at an endpoint, so some $d_i$ can be taken zero. We test each remaining pair $i<j$ with $d_i=cm$, $d_j=(1-c)m$, $0\le c\le1$.

For $x,y>0$ let $u=y/x$, $v=-w$. Then $x=v(1+u)/u$, $y=v(1+u)$ and $0<u,v\le1$. Use the two charts below with $a,b\in[0,1]$. The entries in the last column give $q(x,y,w)$, hence $qz_i$ by adding $q$ and halving.

| Domain | $(u,v)$ | $q$ | $q(x,y,w)$ |
|---|---|---|---|
| $v\le u$ | $(a,ab)$ | $1$ | $(b(1+a),ab(1+a),-ab)$ |
| $u\le v$ | $(ab,b)$ | $a$ | $(1+ab,ab(1+ab),-ab)$ |

When $y=0$ the first chart with $a=0$ covers $0\le x\le1$, and the second with $b=0$, $a>0$ covers $x\ge1$. Only positive denominators represent finite states. The polynomial test also covers the limiting face $q=0$.

**Case M.** The two smallest $z_i$ sum to one. For fixed $d_1$ the expression in (6) is affine in $d_2$ with $d_2+d_3=m-d_1$, because their two quadratic coefficients sum to zero. This uses no definiteness on the entire diagonal plane. Set one of $d_2,d_3$ to zero. Label the entry paired with the remaining one by $t$, so $0\le t\le1$, and take

$$
 q=1-b,\qquad q(z_1,t,1-t)=\big(q\max(t,1-t)+b,qt,q(1-t)\big).
$$

Use $t=a/2$ or $(1+a)/2$, with $0\le a,b\le1$. The two potentially nonzero diagonal entries are $cm,(1-c)m$, in that order. The charts cover the boundary since the excess of $z_1$ above $\max(t,1-t)$ ranges over $[0,\infty)$.

**Exact certificate.** In every chart compute $q^3(C_*-J)$ using the scaled variables. Thus the first sum in (6) uses an additional factor $q$, while the last uses $2qz_i-q$ and $(qd_i)^2$. The separate degrees in $(a,b,c)$ are bounded by $(6,6,2)$ in G and $(3,3,2)$ in M. This follows from the displayed polynomials, since $qz_i$ has degrees at most $(2,2)$ or $(1,1)$ in the first two variables and $qd_i$ is also linear in $c$.

In degree $n$ the Bernstein coefficient of the monomial $t^j$ at index $i$ is $\binom ij/\binom nj$ for $i\ge j$ and zero otherwise. Apply this in each variable. If some coefficient is negative, halve the box along the next variable, cycling $a,b,c$ starting at $a$. Recompute by midpoint subdivision. The basis functions $\binom ni t^i(1-t)^{n-i}$ are nonnegative and sum to one. The final coefficients are all nonnegative, which proves (6) throughout each closed box.

| Case and chart | Final boxes, in pair order $(1,2),(1,3),(2,3)$ in G | Coefficients |
|---|---:|---:|
| G, first | 53, 8, 1 | 9,114 |
| G, second | 15, 18, 1 | 4,998 |
| M, $t=a/2$ | 43 | 2,064 |
| M, $t=(1+a)/2$ | 76 | 3,648 |

One checker expands (6) symbolically and asserts the degrees. A second interpolates from the original trace at the scaled diagonal matrices and subdivides by an explicit binomial formula. Together they check 215 boxes.

## 5. Matrix leaves reached without a hit

Set $a=1/3$, $b=2/3$ and let $h_1\ge h_2\ge h_3$ be the eigenvalues of $H$. At a leaf the optimizer has entries $z_i=\max(0,h_i,s+ah_i)$ in this order. We first obtain $h_1\ge x_0$, with

$$
 x_0=K-3/2\quad\text{in G},\qquad x_0=2K-3\quad\text{in M}.
$$

For G, $2Z-I\succeq(2/3)((K-3/2)I+H)$. For symmetric trace-free $L$, $\operatorname{tr} L^4=|L|^4/2$ by substituting its third eigenvalue as minus the sum of the first two. Subtract the scalar part of $L^2$ to get
$|\operatorname{tr}(HL^2)|\le |H|\,|L|^2/\sqrt6$. Since $|H|\le\sqrt6\,h_1$ by the ordered trace-free spectrum, $h_1\le K-3/2$ would force a stop. Likewise $h_2\ge1$ and $(h_1-1)(h_2-1)\ge1/4$ would force G, since $S$ then dominates the diagonal $(2h_1-1,2h_2-1,-1)$, which has nonnegative pair sums and diagonal determinant. For M, use $1>z_2+z_3\ge(2K-h_1)/3$ and $h_2\le z_2<1$.

Using the maximizing test from §2 and $k=3/2$ gives $|H|^2+\mathcal V(-H,H)=\sum_i w(h_i)$, where $d_s=(2-a)s-1$, $e=8/27$ and

$$
 w(v)=
 \begin{cases}
 v^2 & v\le-K,\\
 s^3-2s^2v-d_sv^2-ev^3 & -K\le v\le K/2,\\
 (1-K)v^2 & v\ge K/2 .
 \end{cases}
$$

The middle polynomial minus the lower one is $(s+av)^2[s+(a-3)v]$. Its difference from the upper one is $(s-bv)^3$. Consequently the pieces meet with matching first derivatives. On $v\ge0$ the function is concave since each applicable second derivative is negative. There $w(v)=(1-K)v^2+(s-bv)_+^3$. Write the scalar deficit as $\mathcal D=3s^3-\sum_i w(h_i)$ and $\Delta=3s^3-C_*$. We need $\mathcal D\ge\Delta$.

### One positive eigenvalue

Let the spectrum be $(y,-u,-v)$ with $u,v\ge0$, $u+v=y\ge x_0$. If $y\le K$ the negative entries are on the middle branch. At $y$ the upward correction to the middle polynomial is $(by-s)_+^3\le(b-a)^3 y^3$. Using $y^2+u^2+v^2\ge3y^2/2$ and $y^3-u^3-v^3=3yuv\ge0$ yields

$$
 \mathcal D\ge[3d_s/2-K(b-a)^3]x_0^2>\Delta.
$$

For $u\ge0$ put $\theta=u/K$. Direct substitution gives

$$
 w(-u)-u^2=s^3[(1-\theta)_+^3+6k\theta(1-\theta)_+^2]\le s^3(1+8k/9)
$$

since $\sup_{\theta\ge0}\theta(1-\theta)_+^2=4/27$. For $y\ge K$ use $u^2+v^2\le y^2$ and $K>2$ to get

$$
 \mathcal D\ge3s^3-2s^3(1+8k/9)+(K-2)K^2>\Delta.
$$

The strict comparisons follow by substitution of either row of §2.

### Two nonnegative eigenvalues

Write the spectrum as $(r+t,r-t,-2r)$, $0\le t\le r$. Then $r\ge x_0/2$. The sum of the two positive-branch terms is nonincreasing in $t$ by concavity. Up to $r=K/2$ setting $t=0$ gives $\mathcal D\ge6r^2(d_s-er)$. The only stationary point of this cubic for $r>0$ is a maximum.

**Case G.** On $[x_0/2,K/2]$ both endpoint values of the cubic exceed $\Delta$. Put $\alpha=6-2K=37/50$ and $\beta=2(K-1)$. On $[K/2,3/2]$ setting $t=0$ gives $\sum_i w(h_i)\le\alpha r^2\le9\alpha/4=333/200<C_*$. For $r\ge3/2$, we have $t^2\ge(r-1)^2-1/4$, as strict reversal would force a G stop. The possible cubic correction from $r-t$ is at most $s b^2t^2$ because $0\le r-t$ and $r\ge s/b$. Since $\beta-s b^2\ge3\alpha$,

$$
 \sum_i w(h_i)\le\alpha r^2-3\alpha[(r-1)^2-1/4]
 =9\alpha/4-2\alpha(r-3/2)^2<C_*.
$$

**Case M.** Here $r\ge x_0/2=203/200>1$ and $r-t<1$. Up to $r=K/2$, first decrease $t$ to $r-1$ by concavity. Both arguments are now at least one, where $-w''\ge2$ on both pieces because $2d_s+6e>2$ and $2(K-1)>2$. Hence $\mathcal D\ge6r^2(d_s-er)+2(r-1)^2$. The right side is concave on this interval since $12d_s+4-36e<0$. Both endpoint values exceed $\Delta$.

For $r\ge K/2$ decrease $t$ to $r-1$ again. Only the argument at one contributes a possible cubic correction. With $\beta=2(K-1)>\alpha=6-2K>0$ we have

$$
 \sum_i w(h_i)\le \alpha r^2-\beta(r-1)^2+(s-b)^3
 \le\frac{\alpha\beta}{\beta-\alpha}+(s-b)^3<36/25 .
$$

The last margin is $182289119/22248000000$. This proves (5) at all missed leaves.

## 6. A different potential on a fixed frame

On a fixed orthogonal frame all $N$ are diagonal, so all physical states are diagonal. In the model use the fixed-frame subclass of §1. In this section $P_i,h_i$ denote the diagonal entries of $P,H$, and $C_*=5/4$. We work in case F and use the same preparation and refinement as in §2. To distinguish the inverse profile from a phase fraction, we write it as $\pi$.

### Profile and convexity

Set $K=3.03$, $b=4.62$, $e=2.17$, $d=1.68$, $a=.55$ as exact rationals. Let

$$
 \pi(r)=K-br+(b-e)(r-a)_++(e-d)(r-1)_+,\qquad r\ge0.
$$

Take $z(P)=0$ for $P\ge K$ and otherwise the inverse $\pi^{-1}(P)$. Here $K$ denotes the profile intercept only. In a single coordinate write

$$
 \phi(P,h)=\int_P^\infty(z(t)^2-2hz(t))\,dt+
 \int_{-\infty}^P(h-z(t))_+^2\,dt .
$$

Both integrals are finite. This function is convex in $h$ for fixed $P$. It is convex in $P$ for fixed $h$ because

$$
 \phi_P=h^2-(z(P)-h)_+^2
$$

is nondecreasing. Use $\Psi=\sum_i \phi(P_i,h_i)$ on diagonal matrices, with subscripts denoting coordinate entries. Here $H_i=h_i$ in the fixed basis. At scalar roots $\Psi_0\ge3 \phi(r,0)\ge0$ by trace freeness and Jensen.

For model splits along coordinate $j$, $H_j$ is fixed and the other two entries of $P$ are fixed. The supporting line in $P_j$ costs at most $dH_j^2$ in expectation since $E_c(P_j'-P_j)=-d$ and $\phi_P\le H_j^2$. The remaining entries use Jensen in the martingale $H_i$. Thus $\Psi\le C+E_c\Psi'$ including at zero drift.

For physical splits along $j$ use the normalized fraction $\rho=p/\ell$. The sum $a_0=P_j+\rho$ is fixed across the split. Under the selected weights,

$$
 E_c(1/\rho')=\frac{\ell}{p}\sum_{i:p_i>0}s_i\le\frac1\rho.
$$

The inequality is strict if a child has zero selected mass. The active-coordinate cost is exactly $E_c[\rho'(H_j')^2]-\rho H_j^2$. Define $G(u,h)=\rho h^2+\phi(a_0-\rho,h)$ with $\rho=1/u$. It is convex in $(u,h)$ and nonincreasing in $u$. Indeed, writing $v=(z(a_0-\rho)-h)_+$, the derivative with respect to $\rho$ at fixed $h$ is $v^2$. Along any affine segment in $(u,h)$, $\ddot\rho=2\dot\rho^2/\rho$ and

$$
 \ddot G=2\rho\left(\dot h-\frac{v}{\rho}\dot\rho\right)^2+
 \phi_{PP}\dot\rho^2+ \phi_{hh}\dot h^2\ge0 .
$$

Here $\phi_{Ph}=2h+2v$, which gives the mixed term in the square. The first derivatives of $\phi$ are locally Lipschitz. For $\phi_P$ this follows directly from its formula. For $\phi_h$ differentiate under the integral sign. On any bounded set of $(P,h)$ the integrands in

$$
 \phi_h(P,h)=-2\int_P^\infty z(t)\,dt+2\int_{-\infty}^P(h-z(t))_+\,dt
$$

can be integrated on a common bounded interval since $z$ vanishes on the right and tends to infinity on the left. The positive part is Lipschitz, and moving an endpoint by a small amount changes either integral by at most a constant times that amount. Hence $G$ is locally $C^{1,1}$ for $u>0$. Along a generic segment the formula for $\ddot G$ holds almost everywhere and the first derivative is absolutely continuous, so $G$ is convex on the segment. Approximate a segment lying on a breakpoint, for example $a_0-\rho$ constant at a knot or $h$ equal to a plateau height, by generic segments. The convexity inequality passes to the limit by continuity.

Finally, $\partial_uG=-\rho^2v^2\le0$. Since $E_c H'_j=H_j$, Jensen's inequality gives

$$
 E_cG(1/\rho',H'_j)\ge G(E_c(1/\rho'),H_j)\ge G(1/\rho,H_j).
$$

This is the required estimate in coordinate $j$. The other two coordinates use Jensen's inequality in $H_i$ at fixed $P_i$. Thus $\Psi\le C+E_c\Psi'$ in both settings.

### Comparison at a stop

Use the diagonal matrix $R$ with entries $R_i=\max(h_i,z(P_i))$ in place of the matrix maximizer. At the prepared root $r\ge K$ and $H=0$, both the potential and the matrix vanish. Stop when the two smallest entries of $R$ sum to one, refining toward selected endpoints where the sum reaches or exceeds one. Along an edge toward a zero-mass child $H$ stays fixed and only the active coordinate of $P$ increases. No $R_i$ can increase on such an edge.

Freeze $R$ at a hit. The covariance estimate of §3 applies exactly as in M. Thus (3) gives

$$
 B_\eta-A_\eta\ge\sum_i\big[Q_i(2R_i h_i-R_i^2)-h_i^2\big]-\mathcal L_\eta .
$$

It remains to verify (4) at hits and at leaves missed by the stop.

To that end let

$$
 f(r,u)=u^2+\int_{\pi(r)}^\infty (z(t)^2-2uz(t))\,dt-(\pi(r)+u)(2ru-r^2).
$$

At $r=R_i,u=h_i$, this equals $u^2+\phi(P_i,u)-Q_i(2ru-r^2)$. For $R_i=z(P_i)>0$ the second integral in $\phi$ vanishes. When $R_i=h_i>0$ use $\phi_P=u^2$ on $P_i\ge \pi(u)$. At $R_i=0$ both integrals vanish. The integral in $f$ is

$$
 (b-e)l^2(l/3-u)+(e-d)q^2(q/3-u)+d r^2(r/3-u),
 \qquad l=\min(r,a),\quad q=\min(r,1).
$$

Define $W(u)=f(\max(u,z(-u)),u)$. This is the terminal contribution. For any feasible $P_i\ge-u$ we have $f(R_i,u)\le W(u)$ because $\partial_r f=2(r-u)(\pi(r)+u)$ and $\max(0,u)\le R_i\le\max(u,z(-u))$. When the terminal maximizer is zero or $u$, both choices coincide. Otherwise $\pi(r)+u\ge0$ for $r$ up to the terminal maximizer.

### Boundary certificate

At a hit write the two smallest entries in descending order as $y,1-y$ with $1/2\le y\le1$. Let their corresponding $H$ entries be $u,v$, and write $w=-u-v$ for the third. It suffices to prove

$$
 f(y,u)+f(1-y,v)+W(w)\le5/4. \tag{D}
$$

For $0<r\le1$, the entry $t$ paired with $r$ satisfies $-\pi(r)\le t\le r$. Indeed either $t=r$ or $P_i=\pi(r)$, and $\pi(r)+r>0$ there. At $r=0$ only $t\le0$ is necessary.

First impose both interval bounds even at $r=0$. At fixed $y,w$ the left side is affine in $u$ because the coefficients of $u^2,v^2$ are $1-2y,2y-1$. Thus one of the four interval endpoints for $u,v$ suffices. For each endpoint the admissible $(y,w)$ are cut out by the opposite pair of inequalities and the range of $y$. Split $y$ at $a$, and split $-1\le w\le2K$ at $-\pi(a),-\pi(1)$ and $r_0=477/272$, where $\pi(r_0)=-r_0$. Each region is polygonal, and the slack in (D) there is a polynomial of total degree at most three.

The companion program proof.py clips these rectangles, triangulates each polygon by a fan and tests all ten degree-three Bernstein coefficients on each triangle. It subdivides into four midpoint triangles when needed. The 79 final triangles all give strictly positive coefficients with least $4737146693/91080821760000$. The Bernstein weights are nonnegative and sum to one. In detail, vertex coefficients are vertex values, the two inner coefficients on each edge follow by evaluating at thirds, and the last coefficient follows by evaluating at the barycenter. This interpolation is valid by the polynomial degree bound.

A second implementation integrates the branches symbolically, constructs the polygons by half-plane intersections, and converts powers to barycentric Bernstein coefficients.

The remaining case $y=1,v<-K$ has $w>K-1>r_0$. Allow all $-\pi(1)\le u\le1$ at such $w$. By affinity it suffices to take the two endpoints. Both slack cubics have positive power coefficients in $w-(K-1)$, as checked in proof.py.

### Missed leaves

Sort the three leaf entries as $w\ge u\ge v$. The terminal map $t\mapsto\max(t,z(-t))$ is nondecreasing. Denote its values at $u,v$ by $y,z_0$, so $y+z_0<1$. Since $y\ge z(-u)$ and $\pi$ is decreasing, $\pi(y)\le\pi(z(-u))=\min(-u,K)\le-u$. The identity also covers $z(-u)=0$. Thus $u\le-\pi(y)$, and the same argument gives $v\le-\pi(z_0)$. In particular $u\le -\pi(1)=39/80$ and $w\ge \pi(y)+\pi(z_0)\ge 2\pi(1/2)=36/25$ by convexity of $\pi$.

Increase $u$ and decrease $w$ by equal amounts until $y+z_0=1$. The bounds just obtained persist, so the ordering is preserved. During this motion

$$
 W'(u)\ge 2u-3\ge-w-3\ge W'(w).
$$

The middle inequality is $u\ge v$. For $u<-K$, $W(u)=u^2$. On $[-K,-\pi(a)]$ and $[-\pi(a),-\pi(1)]$ the first comparison is quadratic on each interval. The checker tests its Bernstein coefficients on ten equal subdivisions. For $w$ in $[36/25,r_0]$ the final comparison is likewise quadratic and a single Bernstein test suffices. Beyond $r_0$ it has positive power coefficients in $w-r_0$. One-sided differentiation suffices at knots since $W$ is continuous. Thus the sum of terminal contributions does not decrease up to the hit, where (D) applies.

## 7. Transfer to physical laminates and conclusion

On a physical tree at scale $\ell$, including each refined physical copy, put $F=H^\prime-H$ on selected edges. We claim

$$
 \ell^{-1} E\sum\sigma_{\min}(F)^2
 \le B-\operatorname{tr}\!\big[(P_0+H_0/3)H_0^2\big]
       -\tfrac23 E\operatorname{tr}H_T^3
 \le \tfrac{11}{3} B.
$$

**Proof.** For a split with normal projector $N$, define $D=Q+(p/\ell)N$. Both

$$
 D,\qquad D+F=Q'+(p'/\ell)N
$$

are positive semidefinite of trace $1/\ell$. The equality uses the physical rule $P'=P+(p-p')N/\ell$. Hence $D+F/3$ has the same two properties and

$$
 \ell^{-1}\sigma_{\min}(F)^2\le\operatorname{tr}[(D+F/3)F^2].
$$

The term $F/3$ allows an exact cubic telescoping. Indeed write $\mathcal W(P,H)=\operatorname{tr}[(P+H/3)H^2]$. By cyclicity of the trace and $E_c F=0$,

$$
 E_c\operatorname{tr}[(H+F/3)F^2]
 =\tfrac13\left(E_c\operatorname{tr}(H')^3-\operatorname{tr}H^3\right).
$$

The split cost satisfies $\ell C=E_c[p'|H'n|^2]-p|Hn|^2$. Substituting $P'=P+(p-p')N/\ell$ gives

$$
 C=\operatorname{tr}(PH^2)-E_c\operatorname{tr}(P'H'^2)
    +E_c\left[\operatorname{tr}(PF^2)+\frac p\ell|Fn|^2\right].
$$

Combining the two identities yields

$$
 E_c\operatorname{tr}[(D+F/3)F^2]
 = C+ E_c\mathcal W(P',H')-\mathcal W(P,H).
$$

Summing proves the first bound, since $P_T=-H_T$. The root value $\mathcal W(P_0,H_0)$ is nonnegative, because $P_0+H_0/3=(2P_0+Q_0)/3\succeq0$.

For the terminal term use (1) at $s=0$, $k=1/3$, for which the test in §2 at a leaf has eigenvalues $z=(3/2)v_+$ for the eigenvalues $v$ of $H_T$. Substituting in the objective gives $\mathcal V(-H_T,H_T)=-(3/4)\operatorname{tr}[(H_T)_+^3]$. The nonnegative root value and (1) therefore imply

$$
 E\operatorname{tr}[(H_T)_+^3]\le4B/3 .
$$

For any trace-free symmetric $3\times3$ matrix, $-\operatorname{tr}(H^3)\le3\operatorname{tr}(H_+^3)$. If its eigenvalues are $u,v,-u-v$ with $u,v\ge0$, this follows from $(u+v)^3\le4(u^3+v^3)$. For the other sign pattern the left side is nonpositive. The second bound follows by substitution.

### Summing on the prepared tree

For each of G, M and F, sum the corresponding split inequality down to the stopping line. Apply (4) to each remaining subtree. The two potential values at each stop cancel, and the initial value is zero. We obtain

$$
 B-A\ \ge\ -C_*-E\mathcal L_\sigma.
$$

In G or on a tree consisting entirely of model steps the loss is zero. For M and F applied to physical data the loss can be bounded on the whole tree. In the artificial prefix every increment annihilates its normal, so its least singular value is zero. Refining those model steps duplicates entire physical copies with unchanged initial states. Within each such copy, including any physical refinements, the estimate above applies with its own root and the same $\ell$. The copies have conditional costs whose weighted average equals $B$, since the artificial prefix has zero cost. Applying the transfer estimate to each whole physical copy matters here. At an interior stopping point $\mathcal W(P,H)$ can have either sign, whereas the initial value for each copy is nonnegative. Applying Cauchy–Schwarz with $E\sum|F|^2=E|H_T|^2-|H_{\rm initial}|^2=A$ now gives

$$
 E\mathcal L_\sigma
 \le\sqrt{2E\sum |F|^2}\sqrt{E\sum\sigma_{\min}(F)^2}
 \le\sqrt{(22/3)\ell AB}.
$$

### Choosing the scale

In G, $Y\ge\ell X-(5/3)\ell^3$ for all $\ell>0$. The maximum on the right for $X>0$ is $2X^{3/2}/\sqrt{45}$. In M and F we obtain, at every physical scale,

$$
 Y\ge\ell\big(X-\sqrt{22XY/3}\big)-C_*\ell^3 .
$$

For $D=X-\sqrt{22XY/3}>0$, take $\ell=\sqrt{D/(3C_*)}$ to obtain $Y\ge2D^{3/2}/\sqrt{27C_*}$. Rearranging gives the second inequality of Theorem 1, which is immediate for $D\le0$. To see the limiting consequence, for $X>0$ put $\mathcal R=Y/X^{3/2}$. Then

$$
 1\le (27C_*/4)^{1/3}\mathcal R^{2/3}
     +\sqrt{22\mathcal R/3}\,X^{1/4}.
$$

Along any subsequence realizing a finite limit inferior the last term vanishes, so that limit is at least $2/\sqrt{27C_*}$. This also explains why a limiting coefficient should not be substituted indiscriminately into a finite-shift estimate. At $X=0$ both assertions on the pair are immediate.

For clarity about the finite range, fix a comparison coefficient $0<c<c_\infty=2/\sqrt{27C_*}$. The second estimate of Theorem 1 alone forces $\mathcal R>c$ whenever

$$
 0<X<\left(\frac{1-(c/c_\infty)^{2/3}}{\sqrt{22c/3}}\right)^4.
$$

Indeed the preceding right side in the bound on $1$ is increasing in $\mathcal R$ and is strictly less than one at $c$ in this range. In M, taking $c=2/\sqrt{45}$ gives an upper endpoint of approximately $1.0703\times10^{-6}$. This comparison of lower estimates gives no information about transitions in the sharp physical infimum.

Finally, divide all model states by any $\ell>0$ in M or F. Scaling back gives $B\ge\ell A-C_*\ell^3$. The same optimization proves Theorem 2. For physical data obeying $(H'-H)n=0$ on selected edges, $d=(E_c p'-p)/\ell=\operatorname{Var}_{\rm raw}(p')/(p\ell)$ and the cost is $d|Hn|^2$. The original selected tree with zero-probability children removed is already a finite model, so we can apply that result directly.

## 8. Verification and scope

The two checks for each boundary use different polynomial representations. In the archive, run the following commands from the extracted root with assertions enabled.

~~~sh
python3 background/matrix_power.py
python3 background/matrix_audit.py
python3 background/proof.py
python3 background/power_diagonal.py
python3 background/check_transfer_11_3.py
python3 background/check_frame_stop.py
python3 background/check_staircase.py
~~~

The first two commands check §4, and the second also checks the scalar margins in §5. The next two check the fixed-frame proof in §6. The fifth program checks the physical transfer estimate and both inequalities of Theorem 1 numerically. The sixth follows a physical split in F to a boundary hit and checks the recombination and cost exactly, using floating point for the square-root loss comparisons. The last program checks the appendix by evaluating its recursion in rational arithmetic for $2\le n\le14$. The exact polynomial certificates cover their stated domains. They do not certify the preceding reductions or the general claims about arbitrary trees. The random transfer tests use prescribed refinements. The individual example in F checks a crossing for a specific tree. The global and limiting constants are lower bounds. There is no claim that they are sharp or that the argument applies to general composites.

## Appendix. A fixed-frame staircase upper bound

For every $0<f<1$, write $g=1-f$. For each integer $n\ge2$ and $0<\ell\le g/(6n)$ we construct a finite laminate using only three orthogonal directions, with

$$
 X=3n(n-1)\ell^2,\qquad
 Y=n(n-1)(2n-1)\ell^3,\qquad
 \frac{Y^2}{X^3}=\frac4{27}+\frac1{27n(n-1)} .
$$

The selected paths also form a finite model with $H_0=0$. Thus $2/(3\sqrt3)$ is an upper bound on the best possible universal coefficient in each of the global, small-shift and model inequalities, even on a fixed frame.

### Two elementary operations

Use the path variables of §1 at scale $\ell$. Identify diagonal matrices with triples, put $m=H$ and $b=Q=P+H$, and use $\mathbf1=(1,1,1)$. We prescribe $b\ge0$, $\sum_j m_j=0$ and local phase fraction $p=1-\ell\sum_j b_j$. Starting at $P_0=g\mathbf1/(3\ell)$, we specify the tree from the outside inward.

- A coat along $e_j$ subtracts $d\in(0,b_j]$ from both $b_j$ and $P_j$, fixing $m$. The selected child has fraction $p+\ell d$ and raw share $p/(p+\ell d)$. The other child is pure phase $\chi=0$. The selected cost is $d m_j^2$.
- A split normal to $e_k$ keeps $P$ and $p$ fixed. Give its children the same $m_k$ and choose their shares so the mean of $m$ is the parent value. Raw and selected shares coincide, and the cost is zero.

Omit zero coats and zero shares. When $b=0$ the node is a pure $\chi=1$ leaf. These instructions realize the prescribed states physically. Indeed the root and the increments of $P$ agree with §1, the terminal condition gives $H_T=-P_T$, and the selected martingale property determines $H$ back to the root. Both cost formulas follow by substituting $J=pH$ into the physical cost. Every selected increment of $H$ annihilates the normal.

For a short example take $b_0=(g/(2\ell),g/(2\ell),0)$ and $m_0=b_0-P_0$. Exhaust both positive entries by coats. Then $X=\ell^2|m_0|^2=g^2/6$ and $Y=\ell^3\sum_j b_{0j}m_{0j}^2=g^3/36$. The ratio $1/\sqrt6$ is the first value in the displayed sequence. The following construction lowers it as $n$ increases.

### The staircase

Begin with $m=0$. Three coats, each of size $g/(3\ell)-2n$, bring $P=b$ to $2n\mathbf1$ at zero cost. Use a nonnegative integer triple $a$, initially zero, and a distinguished index $i$, initially arbitrary. The states are

$$
 S=\sum_j a_j,\qquad P=2n\mathbf1-2a,\qquad
 m=a-Se_i,\qquad b=P+m .
$$

To increment $j\ne i$, take a coat of size two along $e_j$ and replace $a$ by $a+e_j$. Split along the remaining axis into states distinguished by $i$ and $j$ with shares $S/(S+1)$ and $1/(S+1)$, using the old $S$. The mean of their $m$ values is $a+e_j-Se_i-e_j=a-Se_i$ in the old notation, and the normal coordinate is unchanged.

At the beginning of each round the entries are $(M,t,t)$ up to order, with $M\ge t$ and $M+t\le n$. Stop this stage at equality. Otherwise, if $M>t$ and $a_i=M$, increment the two smaller coordinates successively. The second remains available in either child. In all other cases increment one largest nondistinguished coordinate. Resolve ties arbitrarily. The round increases $M+t$ by one, so this stage takes $n$ rounds. Even between the two increments, any two distinct entries sum to at most $n$. Hence $b_i=2n-a_i-S\ge0$ by adding the two pair bounds involving $i$, and $b_j=2n-a_j\ge0$ for $j\ne i$. Before each prescribed increment of $j$ we have $a_j\le n-1$, since the increment preserves the pair bounds. Thus $b_j\ge2$ when the coat is needed. All selected fractions stay positive.

### Finishing on two axes

At the boundary relabel coordinates so $a=(n-t,t,t)$ and $i$ is 1 or 2. Put $r=n-2t$. Use coats to reduce $b$ coordinatewise to $\widehat b$.

$$
 \begin{array}{c|c|c|c}
 i&m&b&\widehat b\\ \hline
 1&(-2t,t,t)&(0,2n-t,2n-t)&(0,r,r)\\
 2&(n-t,-n,t)&(n+t,r,2n-t)&(0,r,2n-t)
 \end{array}
$$

Call the exhausted axis $k$ and the other axes $u,w$ in decreasing order of remaining budget $(K,r)$. If $r=0$, exhaust $K$ by one coat. Otherwise take a unit coat on $u$ and split normally to $k$ into budgets $(K,r-1)$ and $(r-1,K)$ on $u,w$, with shares $(K-r)/(K-r+1)$ and $1/(K-r+1)$. The mean of their two active budget entries is $(K-1,r)$. Both children have the same $P$, so their $m$ values average to the prescribed parent value. Reorder and repeat until the smaller entry vanishes.

At any node let $A_\eta=E_\eta|H_T|^2$ and $B_\eta$ be the conditional remaining cost. At the start of this two-axis recursion,

$$
 \begin{aligned}
 A_\eta&=|m|^2+2L,\\
 B_\eta&=\sum_j b_jm_j^2-2m_k L+D,\\
 L&=\sum_{j=1}^r(K-j),\qquad
 D=\sum_{j=1}^r(K+j-1)(K-j).
 \end{aligned}
$$

Indeed, at a split the changes of both $b$ and $m$ from their means on $u,w$ are $(\varepsilon,-\varepsilon)$ with $E_c\varepsilon=0$ and $E_c\varepsilon^2=K-r$. Averaging adds $2(K-r)$ to $|m|^2$ and $(K+r-1-2m_k)(K-r)$ to $\sum_j b_jm_j^2$ since the two cubic terms cancel. Restoring the unit coat adds $m_u^2$ to the cost and restores the missing unit of $b_u$ in the sum. Induction from $r=0$ proves both identities. They hold before the preliminary reductions to $\widehat b$ as well, with the original $b$ in the sum and $K,r$ taken from $\widehat b$.

### Evaluation

At each staircase state,

$$
 \begin{aligned}
 A_\eta&=3n(n-1)+\sum_j(-2a_j^2+2a_j+4a_jm_j),\\
 B_\eta-nA_\eta&=-n^3+n+\sum_j\left[\tfrac23(a_j^3-a_j)-2a_j^2m_j\right].
 \end{aligned}
$$

At the boundary these follow by substituting the two rows above, with $K=r$ and $K=2n-t$ respectively, into the two-axis formulas using $L=Kr-r(r+1)/2$ and $D=K(K-1)r+(r-r^3)/3$. For the induction both right sides are affine in $m$ at fixed $a$, so we can replace the two children by their mean. Increasing $a_j$ by one with $m$ fixed and $m_j=a_j$ leaves the first expression unchanged and reduces the second by $2m_j^2$. The coat restores precisely that cost.

At $a=m=0$ we obtain $A=3n(n-1)$ and $B=n(n-1)(2n-1)$. Scaling by $X=\ell^2 A$ and $Y=\ell^3 B$ proves the formulas. Choosing $\ell=g/(6n^2)$ gives $X=g^2(n-1)/(12n^3)\to0$ at every fixed fraction and $Y/X^{3/2}\to 2/(3\sqrt3)$. Alternatively, $\ell=\sqrt{g\delta/[3n(n-1)]}$ realizes each prescribed $0<\delta\le g(n-1)/(12n)$. The construction gives an upper benchmark without establishing sharpness.

## Author and AI assistance

Dylan Taylor directed the research. AI assisted extensively in developing the approach, writing proofs and programs, checking algebra, searching for counterexamples and drafting. Claude, Gemini and Grok provided AI critiques of earlier material. The main paper gives the full disclosure. The licensing terms of Version 2 apply.
