# A sharp constant for near-tent crack shielding

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. PC-90397, 19 December 2026.

## 1. The asymptotic minimum

Use the model and log coordinates of [PC-90397](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90397) [1]. Histories vanish on $[0,1]$ and at $3$ and satisfy $|p'|\le1$. Write
$$
 P(x)=(1-|x-2|)_+,\qquad Q_d(x)=P(x)-(d-2|x-2|)_+ .
$$
Here $D$ is the finite change in Dirichlet capacity and the leading relative shielding is $B=\pi D/2$. By reflection choose $p(2)\ge0$. Then $d=1-p(2)=\|P-p\|_\infty$, since the deficit increases weakly up to 2 and decreases afterwards. Denis Titov [3] found that at fixed sufficiently small $d>0$ the unique maximizer is $Q_d$, and that its loss has order $d^{4/3}$.

**Theorem.** As $d\downarrow0$,
$$
 D(P)-D(Q_d)=K_D d^{4/3}+O(d^{8/3}),\qquad
 K_D=\pi A^2 a^2, \qquad
 a=\left(\frac{2}{3\sqrt2 I}\right)^{2/3},
$$
$$
 I=\int_0^1\sqrt{\frac{1-t^2}{t}}\,dt
   =\tfrac12\operatorname{Beta}(1/4,3/2).
$$
Here $A>0$ is the lower corner amplitude of the unperturbed potential, normalized in §3. In particular, by [3], this is the asymptotic **minimum** loss at uniform distance $d$, with shielding coefficient $K_B=\pi K_D/2$. We certify
$$
 \begin{aligned}
 0.03988467584879567463&< K_D <0.03988467584879567464,\\
 0.06265070231869337122&< K_B <0.06265070231869337123.
 \end{aligned}
$$
The expansion for the specific path is independent of the optimality argument in [3]. We compute a limiting energy on a locally enlarged sector. Reflection removes the mixed first and second modes to the required precision, even though the full domain is asymmetric. We make no global comparison at intermediate deficits.

\newpage

# 2. Separating the two lips

The capacity $C_\delta(q)$ is the infimum of $\int|\nabla u|^2$ in the cut cylinder with value 1 on $x=0$, zero on $x=3$ and on both lips of the slit $y=q(x)$ for $\delta\le x\le3$. The circumference is $2\pi$. Equivalently, use the planar strip between $q(x)$ and $2\pi+q(x)$ with matching traces on $0<x<\delta$ along the two horizontal sides. As in [1, §§4–7] and [2, §1],
$$
 D(P)-D(Q_d)=\lim_{\delta\downarrow0}
             [C_\delta(P)-C_\delta(Q_d)] .
$$
We compare finite energies before passing to this limit.

For $0<\delta<1/2$ introduce the auxiliary planar domain
$$
       \Omega_d^+=\{0<x<3,\ Q_d(x)<y<2\pi+P(x)\}.
$$
Keep the same boundary and matching conventions and denote its capacity by $C_\delta^+$. This is an auxiliary Dirichlet problem, not a wider physical cylinder. Near the lower apex $z_0=(2,1)$ we added a triangular region. Near the upper apex $z_1=(2,2\pi+1)$ the new domain still has the original acute angle $\pi/2$.

**Upper cost.** Uniformly for small $d$,
$$
               0\le C_\delta(Q_d)-C_\delta^+\le C d^4 . \tag{1}
$$
For the first inequality extend by zero the minimizer on the smaller domain. Conversely the auxiliary minimizer lies between 0 and 1 and vanishes on both straight faces of the acute corner inside a fixed disk. Sector separation or comparison with unit circular data gives $|u|\le C r^2$ there, $r=|z-z_1|$. A cutoff test against $u$ times a squared cutoff gives
$\int_{r<2d}|\nabla u|^2\le C d^{-2}\int_{r<4d}u^2=O(d^4)$.
Multiply $u$ by a cutoff zero on $r\le d$, one on $r\ge2d$, with gradient $O(d^{-1})$. The removed closed triangle lies in $r\le d$. The resulting trial is admissible for $Q_d$ and its added energy is $O(d^4)$.

The remaining effect, at the lower lip, is of a much larger order. We calculate it by relaxation of a zero trace on two short rays.

\newpage

## The lower release as a squared dual norm

Let $u_\delta$ be the minimizer for $P$ and extend it by zero into $\Omega_d^+$. Write $\Gamma_d$ for the two old sloping edges over $|x-2|<d/2$. On the variation space $V_{\delta,d}$ of the auxiliary domain (homogeneous Dirichlet data, matching across the gap) let
$$
 \ell_{\delta,d}(v)=\int_{\Gamma_d}(-\partial_n u_\delta)v\,ds ,
 \qquad \|v\|_\nabla^2=\int_{\Omega_d^+}|\nabla v|^2 .
$$
Here $n$ points out of the old domain, and $ds$ is arclength. Then
$$
 C_\delta(P)-C_\delta^+
  =\sup_{v\in V_{\delta,d}}\left(2\ell_{\delta,d}(v)-\|v\|_\nabla^2\right)
  =\|\ell_{\delta,d}\|_*^2 . \tag{2}
$$
Indeed the extended field plus $v$ parametrizes all competitors. In the cross term localize $v$ by a smooth cutoff one near $\Gamma_d$; the remaining part is an admissible old variation on restriction. Integration by parts of the localized term gives just the indicated flux. The $r^{-1/3}$ normal singularity is square integrable on the rays; a small excision gives no vertex source. The formula extends by the trace theorem from smooth local tests. Completing the square gives the last equality.

For fixed $d$ the variation spaces decrease as the gap closes, with intersection $H^1_0(\Omega_d^+)$. In the fixed space with the largest allowed gap the gradient norm is equivalent to $H^1$ by the end conditions. The loads converge in its dual norm to
$$
           \ell_d(v)=\int_{\Gamma_d}(-\partial_n u_P)v\,ds ,
$$
where $u_P$ is the bounded harmonic field with the full zero lips and left data one. Indeed $u_\delta\to u_P$ locally inside by harmonic compactness, boundary reflection and uniqueness with the two exceptional left corners (logarithmic barriers). In a fixed sector at $z_0$ their bounded arc values converge almost everywhere. The separated series of §3 gives convergence of the normal derivatives in $L^2(\Gamma_d)$ by domination, taking $d$ small. Orthogonal projections onto decreasing closed subspaces converge strongly to projection onto the intersection: nestedness makes the squared norm of a projection difference equal the difference of squared norms. Apply this to the fixed limiting load's Riesz representative. Thus (1)–(2) give
$$
    D(P)-D(Q_d)=\|\ell_d\|_{H^1_0(\Omega_d^+),\nabla,*}^2+O(d^4). \tag{3}
$$
The sign of the correction in (3) is nonpositive.

\newpage

# 3. Corner modes and the infinite notch

Use polar coordinates about $z_0$ with $\theta$ measured counterclockwise from the right descending ray. The original sector is
$$
       W=\{Y>-|X|\},\qquad 0<\theta<3\pi/2,\quad \lambda=2/3.
$$
On a smaller fixed sector the bounded potential has expansion
$$
 u_P=\sum_{n\ge1} A_n r^{n\lambda}\sin(n\lambda\theta),\qquad A=A_1>0.
$$
This is the sine series from a fixed circular arc of radius $r_0$, with $|A_n|\le 2r_0^{-n\lambda}$. The first coefficient is positive by the maximum principle. Termwise normal differentiation on either ray for $0<r<r_0/2$ gives inward derivatives with coefficients $n\lambda A_n$ on the right and $(-1)^{n+1} n\lambda A_n$ on the left.

After translating by $z_0$ and dividing by $d$, the lower-only enlarged domain becomes $U_d$. Its infinite model is
$$
 W_*=\{Y>-\max(|X|,1-|X|)\},\qquad
 W_*\cap B_{c/d}(0)\ \subset U_d\ \subset W_* \tag{4}
$$
for a fixed small $c>0$. The first inclusion uses the exact straight edges near the apex; the second uses $P(x)\ge 1-|x-2|$ also on the fixed initial segment. The scaled old edges $\Gamma$ are the two rays truncated at radius $1/\sqrt2$.

Let $\mathcal V$ be the gradient completion of $C_c^\infty(W_*)$, and identify $H^1_0(U_d)$ by zero extension with its closed subspace $\mathcal V_d$. Local $H^1$ control on any sufficiently large fixed disk intersected with $W_*$ follows from Poincaré with zero trace on a nontrivial portion of the graph. Thus the two loads
$$
 L_n(v)=n\lambda\int_\Gamma r^{n\lambda-1}v\,s_n\,ds,\qquad n=1,2,
$$
are bounded on $\mathcal V$ by the trace theorem, applied on the old sector inside such a disk. Here $s_n=1$ on the right and $(-1)^{n+1}$ on the left.

The two-dimensional gradient norm does not change under dilation. Scaling the load in (3) gives on $\mathcal V_d$
$$
              d^\lambda A L_1 + d^{2\lambda} A_2 L_2
                    +O_{\mathcal V_d^*}(d^{3\lambda}). \tag{5}
$$
Indeed the remaining density is bounded by $C d^{3\lambda}r^{3\lambda-1}$ by the geometric series estimate. These estimates are uniform as $d\downarrow0$.

\newpage

# 4. Solving the infinite notch

Use $z=X+iY$ in the enlarged sector. On $W$ set
$$
       S(z)=\operatorname{Im}\zeta,\qquad
       \zeta=(e^{i\pi/4}z)^\lambda ,
$$
using argument in $(0,3\pi/2)$ before exponentiation. Extend $S$ by zero into the added triangle, writing $\widetilde S$ for the extension. To compute the Riesz representative of $L_1$ we need a positive harmonic field in $W_*$ with the same leading behavior at infinity.

**Map.** Put $c_1=1/(\sqrt2 I)$ and use the primitive on the upper half-plane with
$$
  Z(0)=-i,\qquad
  Z'(w)=e^{-i\pi/4} c_1 (w-1)^{1/2}(w+1)^{1/2}w^{-1/2},
$$
taking arguments in $(0,\pi)$ for the three factors. On the real intervals separated by $-1,0,1$ the directions in increasing order are $45,-45,45,-45$ degrees. Each short segment has length $c_1 I=1/\sqrt2$, so the two peaks are at $\pm1/2-i/2$. The outer rays lie on the old lines. This gives a simple boundary.

At infinity expansion and integration give
$$
 Z(w)=e^{-i\pi/4}c_1\left(\tfrac23 w^{3/2}+w^{-1/2}
                         +O(w^{-5/2})\right).
$$
Indeed the constant of integration at infinity lies on both lines by the two real rays and hence vanishes. The Laurent expansion after extracting the half power is uniform through the closed upper semicircle. On a large upper half disk the image arc sweeps the original $3\pi/2$ sector at growing radius, with strictly increasing angle by the differentiated expansion. With the real boundary it winds once about any fixed interior point of $W_*$ and zero times about exterior points for large enough radius. The argument principle (or approximation of the boundary from within) proves bijectivity and excludes interior images on the boundary by openness.

Thus $H(z)=a\,\operatorname{Im} Z^{-1}(z)$ is positive harmonic in $W_*$ with zero boundary data. Substitution into $\zeta$ gives
$$
  \zeta=a(w+w^{-1}+O(w^{-3})),\qquad
  aw=\zeta-a^2/\zeta+O(\zeta^{-3}).
$$

\newpage

## The energy identity

Consequently, on the exterior part of $W_*$
$$
  H=S+a^2r^{-\lambda}\sin(\lambda\theta)+O(r^{-3\lambda}), \tag{6}
$$
with one extra inverse power of $r$ for the gradient of the remainder. Put $V=H-\widetilde S$. This function belongs to $\mathcal V$: it has local finite energy by the corner powers (or conformal invariance), continuous matching across the old edges and zero boundary trace. At infinity $V=O(r^{-\lambda})$ and $\nabla V=O(r^{-1-\lambda})$, so radial cutoff and then bounded-domain approximation give the required density.

For a compactly supported smooth test $v$ in $W_*$ the harmonic term integrates to zero. Integration in the old sector gives
$$
 \int_{W_*}\nabla V\cdot\nabla v
       =-\int_W\nabla S\cdot\nabla v=L_1(v).
$$
The sign is positive because the inward derivative on both rays is positive. By density, $V$ is the Riesz representative and
$$
 \|V\|_\nabla^2=L_1(V)=L_1(H),
$$
where the last expression means just the ray integral, since $S$ vanishes there. The growing field $H$ itself is not being used as a finite-energy test.

Apply Green's second identity to $H,S$ on the old sector out to radius $R$. On the rays the boundary expression $H\partial_n S-S\partial_n H$ integrates to $-L_1(H)$, since the two fields vanish beyond the old exposed segments. The origin contributes nothing by boundedness of $H$ there and the positive power of $S$. Excision at the two peaks is harmless by the local $2/3$ power of $H$ and smoothness of $S$ there. It follows that
$$
\begin{aligned}
 L_1(H)&=\lim_{R\to\infty}
 \int_0^{3\pi/2}(H\partial_r S-S\partial_r H)(R,\theta)\,R\,d\theta\\
 &=2\lambda a^2\int_0^{3\pi/2}\sin^2(\lambda\theta)\,d\theta
   =\pi a^2.
\end{aligned}\tag{7}
$$
Both terms on the arc contribute equally. Keeping only one would halve the energy.

\newpage

# 5. Returning to the finite strip

Let $\Pi_d$ project $\mathcal V$ orthogonally onto $\mathcal V_d$, and let $V_2$ be the representative of $L_2$. In the full infinite space $V$ is even and $V_2$ odd under $X\mapsto-X$, by their defining equations. Hence they are orthogonal. We do **not** use symmetry of the finite strip or of its boundary data.

A radial cutoff equal to one for $r\le c/(2d)$, vanishing before $c/d$ and with gradient $O(d)$, takes $V$ into $\mathcal V_d$ by (4). The discarded squared gradient norm is at most
$$
 C\int_{c/(2d)}^\infty r^{-2\lambda-1}dr
 +Cd^2\int_{c/(2d)}^{c/d}r^{1-2\lambda}dr=O(d^{2\lambda})
$$
by (6). Since orthogonal projection is best approximation,
$$
 \begin{aligned}
 \|\Pi_d V\|_\nabla^2&=\pi a^2+O(d^{2\lambda}),\\
 (\Pi_d V,\Pi_d V_2)_\nabla
  &=((\Pi_d-1)V,V_2)_\nabla=O(d^\lambda).
 \end{aligned}
$$
The first estimate uses the **square** of the cutoff error. The second needs only its norm. These are the two different precisions required to omit the mixed power.

The restricted load in (5) has representative
$$
         d^\lambda A\Pi_d V+d^{2\lambda}A_2\Pi_d V_2+O_\nabla(d^{3\lambda}).
$$
Its squared norm is $\pi A^2a^2d^{2\lambda}+O(d^{4\lambda})$: the nominal $d^{3\lambda}$ cross term has the extra factor $d^\lambda$, the second square is $O(d^{4\lambda})$, and the remaining error has that same order or smaller. Now (3) contributes at most another $O(d^4)$. Since $2\lambda=4/3$, this proves the expansion.

By [3], for all sufficiently small prescribed positive deficits the maximizer of $D$ is $Q_d$. Thus the formula applies to the least loss in both normalizations. It does not give a numerical upper endpoint of this range. The proof of the expansion alone used no signed primitive test from [3].

\newpage

# 6. Computing the corner amplitude

We use the reference Schwarz–Christoffel representation of Titov [3] and the whole-side check from [4]. For the original $P$, let $t_0=0,t_1=1$ and $t_{j+1}=t_j+g_j$, with $g_0=1$. The map from the upper half-plane has derivative
$$
 -K\prod_{j=0}^6(w-t_j)^{\beta_j},
 \qquad 4\beta=(-2,-1,2,-3,-1,-2,1),
$$
with arguments in $(0,\pi)$ and image of zero at the bottom left. The six finite side lengths in order are $1,\sqrt2,\sqrt2,2\pi,\sqrt2,\sqrt2$. Their directions are $0,45,-45,90,135,225$ degrees. Closure fixes the remaining horizontal and vertical sides. The resulting simple positively oriented polygon has the desired geometry; the argument principle gives the conformal map. The potential is $\arg w/\pi$ since only the negative ray has boundary value one.

The lower peak corresponds to $t_2$. Put
$$
            C=K\prod_{j\ne2}|t_j-t_2|^{\beta_j}.
$$
Along the right edge the image direction is $-\pi/4$. Locally
$$
  z-z_0=e^{-i\pi/4}\frac{2C}3(w-t_2)^{3/2}(1+O(w-t_2)).
$$
Expanding $\arg w$ at the positive point $t_2$ therefore gives
$$
   A=\frac{(3/(2C))^{2/3}}{\pi t_2},\qquad
   K_D^3=\frac{1}{4\pi^3 t_2^6 I^4 C^4}. \tag{8}
$$
In particular $A$ is in the original log-coordinate length units; no conversion by a sloping edge's horizontal projection belongs here.

**Numerical enclosure.** The program constant.py imports side.py, computes the beta integral by gamma functions, propagates the full root cube through the first formula in (8), and checks consistency with the cubed identity. At 190 bits we get $A$ within $6\cdot10^{-25}$ of $0.269939377749006671258801$, and $K_D$ within $7\cdot10^{-26}$ of $0.0398846758487956746317365$. Section 7 explains the root verification. The digits in the theorem are outward truncations, not estimates obtained by fitting the loss.

\newpage

# 7. Certifying the polygon

Use the five free gaps and $K$, in relative coordinates about a positive center. For each side $k$ integrate over
$$
 t=t_k+g_k u^4/D_u,\qquad D_u=u^4+(1-u)^4,\quad 0\le u\le1 .
$$
In every distance clear the denominator $D_u$ and remove the endpoint powers explicitly. For $j=k,k+1$ let $b_j=g_k$. Otherwise set $b_j=D_u|t-t_j|$, evaluated by positive gap sums on the real segment. Since $\sum\beta_j=-3/2$, the length differential in $u$ is
$$
 4g_kK\,u^{3+4\beta_k}(1-u)^{3+4\beta_{k+1}}\,
 D_u^{-1/2}\prod_j b_j^{\beta_j}.
$$
The script uses complex ball quadrature with analytic branch checks. Each gap column is obtained by multiplying by the relative logarithmic derivative of this expression, and the scale column is the length itself. Divide by target lengths and subtract one in the residual, denoted $F$. The extra current and mass checks in side.py are inherited from [4], and are not needed for (8).

Start from the positive decimals of [3]. One approximate Newton step gives a new center (use ball midpoints). All residuals and the Jacobian $J$ are computed anew there. With $R=10^{-25}$ the run proves
$$
 \|F(0)\|_\infty<3.1\cdot10^{-29},\quad
 \|J^{-1}\|_\infty<24,\quad
 \|J^{-1}\|_\infty(\|F(0)\|_\infty+32R^2)<R.
$$
For $\|v\|_\infty\le R$ each factor along the segment $sv$, relative to center, has form $(1+s\theta)^b$, $|\theta|\le R$, because all distances are nonnegative combinations of gaps. Including the differential and scale, $\sum|b|\le5$. Two logarithmic differentiations bound the second derivative of the product by $30R^2(1-R)^{-7}$. Taylor's formula and the center length bounds give remainder at most $32R^2$ in the normalized lengths, as in [3]. Thus $v-J^{-1}F(v)$ is a continuous self-map of the closed cube. Brouwer gives a root, and every such root yields the required polygon. No uniqueness of the parameter fit is assumed.

\newpage

# 8. A separate finite-polygon check

The preceding enclosure uses only the original single-turn map. As a diagnostic, polygon.py solves the **two-peak** polygon at seven positive deficits. It inserts three prevertices for each old peak, now with exponents $(2,-2,2)/4$ below and $(-2,2,-2)/4$ above. It uses ten length equations and logarithms of the nine free gaps and scale. To avoid subtracting almost equal prevertices, each normalized distance is evaluated from the nearer endpoint by gap sums. For either polygon, set $M=4K^2\prod_{j>0}t_j^{\beta_j}$. The current difference from [3] is $(2/\pi)\log(M_P/M_{Q_d})$: both maps have exponent $-1/2$ at zero and sum $-3/2$, so the straight reference cancels.

Write $R_d=(D(P)-D(Q_d))/d^{4/3}$. The diagnostic gives:

| $d$ | $R_d$ | $(R_d-K_D)/d^{4/3}$ |
|:---:|---:|---:|
| $1/8$ | 0.040333009 | 0.0071733 |
| $1/32$ | 0.039959324 | 0.0075838 |
| $1/128$ | 0.039896532 | 0.0076484 |
| $1/512$ | 0.039886546 | 0.0076589 |

Changing quadrature from 256 to 384 points changed the normalized values by less than $1.3\cdot10^{-10}$ in this run. These are floating calculations, not error bounds. We do not infer a second coefficient from this table.

## References and attribution

[1] X. Zhang and Z. Cui, [PC-90397 proposal #3419](https://github.com/OpenRSI-Foundation/physics-commons/issues/3419) and [technical note](https://github.com/DelicateNorman/crack-history-shielding/blob/21ef5a69a8f0253679fc417ed7301d65658fbce8/proof.md).

[2] [Full-slope bounds and localization, #3573](https://github.com/OpenRSI-Foundation/physics-commons/issues/3573), [fixed proof](https://github.com/hmyuuu/OP/blob/51a5ea5ddb5d501e41eb42ec361382cb9f7627fa/problems/PC-090397-crack-history-shielding-bounds/proof.md), §1.

[3] D. Titov, [local theorem #3654](https://github.com/OpenRSI-Foundation/physics-commons/issues/3654), [proof](https://github.com/DTitovAI/physics-commons-research/blob/68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93/pc-90397-local-shielding/proof.md), [conformal certificate](https://github.com/DTitovAI/physics-commons-research/blob/68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93/pc-90397-local-shielding/certificate.md) and [initial data](https://github.com/DTitovAI/physics-commons-research/blob/68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93/pc-90397-local-shielding/check.py).

[4] X. Zhang and Z. Cui, [review #3669](https://github.com/OpenRSI-Foundation/physics-commons/issues/3669). We reuse the whole-side integrator from that review. OpenAI Codex (gpt-6.3-astra xhigh) assisted in the derivation, tests and writing.
