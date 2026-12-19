# Integrated local energy and field decay on extremal Kerr

## 1. Statement and conventions

We use units $M=a=1$. All coordinates and norms below can equivalently be taken after rescaling by $M$. Write $x=r-1$, $s=\log x$, $r_*=x+2\log x-2/x$. In terms of the Boyer–Lindquist coordinates use the regular coordinates

$$
 v_0=t+2\log x-2/x,\qquad \phi_0=\phi-1/x .
$$

Thus $v_0$ is advanced time minus $x$. We take the initial slice $v_0=0$ and its stationary translates. Use $d\sigma$ for round area and $d\mu=dx\,d\sigma$. These conventions give a smooth spacelike slice across the horizon. For example the squared norm of $dv_0$ times $\Sigma=r^2+\cos^2\theta$ is $-x^2-4x-4+\sin^2\theta$. Section 8 covers other regular slices, including those agreeing with $t=0$ at large radius. We use the usual regular asymptotically flat end. We also specify the radiation time in the exterior.

**Theorem.** Put $D$ equal to the sum for the initial field and future unit normal derivative of

$$
 \sum_{p+q\le640}\|(1+x)^{20}\partial_x^p\nabla_{\mathbb S^2}^{q} f\|_{L^2(d\mu)} .
$$

For smooth rapidly decreasing data, every $0<a_0<b_0<∞$ and the entire future exterior,
$$
 \int_0^{∞}\left(\int_{0<x<b_0}|\psi|^2d\mu+
 \int_{a_0<x<b_0}(|\partial_{v_0}\psi|^2+|\partial_x\psi|^2+
 |\nabla_{\mathbb S^2}\psi|^2)d\mu\right)dv_0
 \le C_{a_0,b_0}D^2 .
$$
Let $h=2\log x-2/x$ for $x\le1$, $h=-r_*$ for $x\ge2$, with smooth interpolation, and $\tau=t+h(x)$. Then
$$
 (1+x)|\psi|\le C D(1+|\tau|)^{-1/1000},\qquad v_0\ge0.
$$
In particular the bound holds at the future horizon by continuity. Since $|v_0-\tau|\lesssim 1+x$, the estimate also gives $(1+x)^{1-1/1000}|\psi|\lesssim D(1+v_0)^{-1/1000}$ on the entire future exterior. These losses are deliberately generous. They allow at most 640 azimuthal differentiations of either datum, including all differentiations used in summing modes. No constant depends on an azimuthal cutoff. The theorem makes no estimate for nondegenerate transversal derivatives at the horizon.

We give the argument in detail because an estimate for an outgoing inverse alone would leave a causality question. The standard background facts used below are local Cauchy theory and finite propagation for smooth strictly hyperbolic equations on spacelike slices, ordinary differential equation theory, the spectral theorem for the round sphere, elementary Hilbert space and complex analysis, Fourier inversion and Sobolev inequalities. We include the frequency and threshold arguments. In particular no decay, mode stability, limiting absorption or qualitative spacetime integrability theorem on a black hole is assumed.

**Related work.** Gajic (2023, §1.4 and §6) posed the uniformity question, and Gajic (2026, §1.3) described the comparison to a charged scalar equation. Teixeira da Costa (2020) obtained mode stability. A concurrent manuscript by Bo Chen for PC-5850 proves qualitative decay at fixed exterior points and has substantial overlap in the rotated contour and real inverse methods. For the integrated estimate here it is important to retain the radial decay of the kernel in §4. For the uniform field estimate the crucial additional ingredients are the end phase cancellations and the gap-independent angular variation in §6. Specifically, see D. Gajic, arXiv:2302.06636v2 (§1.4 and §6) and arXiv:2603.28874 (§1.3); R. Teixeira da Costa, arXiv:1910.02854 (mode stability and bounded-parameter quantitative estimates); and the concurrent qualitative exterior-decay submission on Physics Commons issue #2643 (PC-5850).

## 2. Separation and a useful normalization

With Fourier convention $e^{-iwt+im\phi}$, the equation $\Sigma\Box_g\psi=F$ has radial and angular expression
$$
 \partial_x(x^2\partial_x)+\frac{((x^2+2x+2)w-m)^2}{x^2}
 +\Delta_{\mathbb S^2}-w^2\sin^2\theta+2mw .
$$
Indeed in $\Sigma\Box_g$ the two squared terms besides the radial and polar divergences are
$-x^{-2}((r^2+1)\partial_t+\partial_\phi)^2+
(\sin\theta\,\partial_t+\csc\theta\,\partial_\phi)^2$.
Set $u=\sqrt{x}\widehat\psi_m$, $k=2w-m$,
$$
 S=wx+2w+k/x,\quad P=x+2+2/x,\qquad
 H(w)=-\Delta_{\mathbb S^2}+\tfrac14+w^2\sin^2\theta-2mw
$$
on the $m$ subspace. Then
$$
 u_{ss}+(S^2-H(w))u=\sqrt{x}\widehat F_m.                     \tag{1}
$$
In particular the radial measure for $|u|^2$ is $ds$.

For real $w$, order the eigenvalues $C=C_j$ starting at $j=|m|$ with unit eigenvectors $Y_j$ including the azimuthal factor. The form of $H$ is the sum of the polar Dirichlet integral, $1/4$ times the norm squared and the potential $(m/\sin\theta-w\sin\theta)^2$. Hence $C\ge1/4$, and by the min-max principle
$$
 |C_j-j(j+1)-1/4|\le w^2+2|mw| .
$$
Eigenvalues in this subspace are simple by the constant polar Wronskian times $\sin\theta$ and smoothness at the poles. Compact resolvent follows by bounded perturbation. At a simple eigenvalue local analytic dependence of the eigenprojection follows by integrating the resolvent Neumann series on a small circle. Put
$$
 N=10+j+|w|,\quad \rho=\min(1,|w|,|k|),\quad D_*=N+|\log\rho|.
$$
We exclude $wk=0$ from real-frequency formulas. For $Q=S^2-C$, write $f_-$ and $f_+$ for the outgoing solutions of $u''+Qu=0$ at $s=-∞,+∞$, respectively. Primes on radial functions denote $s$ derivatives. At the two ends use respectively $Z=|k|/x, |w|x$ and $\epsilon=\operatorname{sgn} k,\operatorname{sgn} w$. Our normalization is
$$
 f= Z^{-1/2}\exp(i\epsilon Z+2iw\log Z)\,b(Z),\qquad b(∞)=1 .       \tag{2}
$$
The conserved currents $\Im(\bar f f')$ are $-\operatorname{sgn} k$ on the left and $\operatorname{sgn} w$ on the right. The Wronskian is $W=f_- f_+'-f_-' f_+$. The scalar Green kernel with derivative jump one is
$$
 G_j(s,t')=f_-(\min(s,t'))f_+(\max(s,t'))/W .                       \tag{3}
$$
The letter $t'$ denotes a logarithmic radius in kernel formulas.

### End estimates and complex continuation

For either end take $B=10^5 N^4$. For $Z\ge B$ one has
$$
 |b-1|\le 1/2,\quad |b_Z|\lesssim N^2/Z,\qquad
 |\partial_w b|+|\partial_w b_Z|\lesssim N^4/Z                    \tag{4}
$$
where the last derivatives hold $C,Z$ fixed on the given signs. Here and below $\lesssim$ allows absolute constants unless a fixed compact set or derivative order is indicated.

For clarity, in the variable $Z$ the equation for $\sqrt Z f$ has coefficient
$[(\epsilon Z+2w+\epsilon wk/Z)^2-C+1/4]/Z^2$ and no first derivative. Factoring off the phase in (2) gives
$b_{ZZ}+2i(\epsilon+2w/Z)b_Z+E b=0$, with
$$
 Z^2 E=2wk-C+1/4-2iw+4\epsilon w^2 k/Z+(wk)^2/Z^2.
$$
Both $E$ and its indicated parameter derivative have modulus $\le100N^2/Z^2$. Integrating the first order equation for $b_Z$ from the end and then integrating again gives a Volterra kernel, up to sign,
$$
 \int_Z^v e^{2i\epsilon(v-u)+4iw\log(v/u)}du
$$
against $E(v)b(v)dv$ for $v\ge Z$. It has modulus at most 4 by one integration by parts using $|\epsilon+2w/u|\ge1/2$ and the integrable derivative of its reciprocal. With one $w$ derivative the bound is $O(1+\log(v/Z))$ by the same integration. The sup norm contraction, differentiation of the integral equation and the once integrated formula give (4). In particular $b_Z\to0$, as needed for the flux.

We record precisely the complex version used later. For bounded parameters near any fixed $wk\ne0$ in the closed upper half-plane, replace $\epsilon Z$ by $\zeta=k/x$ or $wx$, and use the phase $\zeta+2w\log\zeta$ and amplitude $\zeta^{-1/2}$ with a continuous logarithm. This only changes nonzero normalization constants. The same integral construction on rays $0\le\arg\zeta\le\pi$ works uniformly beyond a sufficiently large radius. Indeed the exponential has modulus at most one along increasing radii since $\Im w\ge0$, and integration by parts gives the same bound with constants on compact parameter sets. The construction is holomorphic in the interior and continuous to the edges. To see independence of the integration ray, iterate starting at 1. For fixed lower endpoint the inner primitive times the exponential at the upper endpoint is bounded also on a large connecting arc in the upper sector. Use the path first along the initial circle then out on the new ray. The contribution on the initial circle is bounded for that fixed endpoint, and the radial part obeys the preceding integration by parts bound. Thus the connecting arc integral against $E$ tends to zero at each iteration. Uniform convergence on rays and ordinary continuation on compact intervals give the assertion. In the open upper half-plane the decaying solution is unique up to scale there, by the Wronskian or reduction of order. These constructions also give analytic dependence on a bounded independent parameter $C$.

## 3. Rotation and the transmission bound

For $\Im w>0$, or real superradiance $wk<0$, put
$$
 \theta_*=(\arg k-\arg w)/2,\qquad z=\sqrt{|wk|}e^{i(\arg w+\arg k)/2},
$$
with arguments in $[0,\pi]$. Continue onto $x=e^{i\theta_*} e^s$. Both end arguments now have phase $\arg z$, with $\Im z>0$. On this line
$S=2w+2z\cosh(s+\tfrac12\log|w/k|)$.
For an angular eigenvalue, even complex, taking the inner product with a normalized eigenfunction gives
$C=d+b_0 w^2-2mw$ with real $d\ge1/4$, $0\le b_0\le1$. Writing $c$ for the indicated hyperbolic cosine and using $z^2=wk$ yields
$$
 \Im(\bar w Q)=
 [(4-b_0)|w|^2+8|w|^2c^2+d]\Im w+8|w|^2 c\,\Im z .           \tag{5}
$$
Thus $(\Im(\bar w\bar u u'))'=-(\Im w)|u'|^2-\Im(\bar w Q)|u|^2$ is nonpositive, strictly negative wherever $u\ne0$. A doubly outgoing solution would decay with its derivative at both ends of this line, contradicting integration of this identity. In particular there are no such modes. If $wk>0$ is real the two end currents already have opposite signs.

We need the **uniform** real estimate
$$
                         |W|\ge c_0>0 .                            \tag{6}
$$
When $wk>0$ expansion in the right basis $f_+,\bar f_+$ and flux conservation give $|W|\ge2$. In general if $f_-=A f_++B_1\bar f_+$, then $2|B_1|=|W|$ and $|A|^2-|B_1|^2=-\operatorname{sgn}(kw)$. The corresponding assertions hold at the other end. By conjugation one can take $w>0$ in the remaining proof, so $m>2w>0$.

First consider $N$ bounded and $w$ bounded below by a positive number, allowing $k\uparrow0$. If $W\to0$ along a sequence, $|A|\to1$. On the rotated line $\theta_*=\pi/2$ the Cauchy data of $f_+$ on a fixed compact interval are uniformly bounded and bounded away from the zero pair. This follows from (2)–(4) at a fixed large positive radius, the unit flux there and bounded transfer matrices and inverses along bounded paths in the log plane. The continuation of $\bar f_+$ from the real line has bounded data there too, with no assertion about its behavior at the rotated end. Hence on this interval the data of $f_-$ differ from those of $A f_+$ by $o(1)$. But the rotated flux in (5) for $f_-$ at $s=0$ is nonpositive, and for $f_+$ there it is bounded below by a positive constant. Indeed integrate to the right over $0\le s\le1$, where $2c\Im z=w e^s+|k|e^{-s}$, and use decay at the right end. The integral of $|f_+|^2$ there is bounded below by compactness of the bounded coefficients and nonzero limiting Cauchy data. This proves the bounded-parameter assertion.

For the other cases we give a real barrier argument. Here $S$ increases strictly from $-∞$ to $+∞$. The forbidden interval is $|S|<\sqrt C$. Moreover
$$
 C\ge (m-w)^2+1/4,\qquad C\ge j(j+1)+1/4-2mw,
$$
so $\sqrt C\gtrsim N$ with an absolute constant. Suppose $|W|\le1$. Then $f_-$ has bounded coefficients at both ends. On either allowed component the energy
$E_0=|f_-'|^2+Q|f_-|^2$ satisfies $E_0'=Q'|f_-|^2$, hence decreases towards the turning point. The tail bounds at $Z=B$ give $|f_-'|\lesssim N^2$ at both turns. The endpoints $Z=B$ in these statements lie on the corresponding allowed components, since $|wk|\ll B^2$ and $|2w|+\sqrt C\ll B$.

The unit current prevents zeros. The function $y=|f_-|$ satisfies
$$
                    y''=(C-S^2)y+y^{-3}
$$
on the forbidden interval. It follows that $|y'|\lesssim N^2$ throughout. The core $|S|\le\sqrt C/2$ has length bounded below absolutely, since
$S'=\sqrt{(S-2w)^2+4w|k|}\lesssim N$ there. On this core $y''\gtrsim N^2 y+y^{-3}\gtrsim N^{3/2}$. In a fixed subinterval of length $4h_0>0$ one half directed out from the midpoint has nonnegative initial outward derivative. After distance $h_0$ on that half the value is at least $c N^{3/2} h_0^2$. Hence on the next $h_0$ one has $y''\gtrsim N^{7/2}$, contradicting the derivative bound as $N\to∞$. For bounded $N$ and $w\downarrow0$ the core length tends to infinity, since it is the integral of $[(S-2w)^2+4w|k|]^{-1/2}$ across the core. Already $y''\gtrsim1$ gives a contradiction. Together these arguments prove (6).

## 4. Real inverse bounds

Define $a_j(s)=\min(1,\sqrt{B/(|w|x)},\sqrt{Bx/|k|})$. We claim
$$
 |G_j(s,t')|\lesssim D_*^8 a_j(s)a_j(t'),\qquad
 \int a_j(s)^2ds\lesssim D_* .                                    \tag{7}
$$
Between the two tail endpoints the length is $\log(B^2/|wk|)\lesssim D_*$. Between each tail endpoint and the first turn or potential minimum reached monotonically in $Q$, the corresponding outgoing basis has derivative $O(N^2)$ and value $O(D_*^3)$ by the energy argument. For $wk>0$, $|S|$ has a single minimum, so divide there if there is no forbidden interval. For $wk<0$ divide at the forbidden interval. On each allowed portion the basis from the other end **divided by** $W$ has bounded expansion coefficients by (6) and flux. This proves (7) for two points on the same allowed portion and for points on opposite allowed portions by (3), retaining the decay (2) for points in the tails.

If one point lies in the forbidden interval, first hold the exterior point fixed. The modulus on the interval is bounded by the larger endpoint value, since $|u|''\ge0$ there for homogeneous solutions, in the convex sense at zeros. This proves the estimate for one interior point, including by symmetry. With both points inside, the modulus is convex on either side of the pole and its derivative can jump down by at most one at the pole (at a zero the jump is nonnegative). Its excess over the linear interpolation of its endpoint values is at most the interval length by adding the piecewise linear Dirichlet tent of derivative jump $-1$ to that interpolation. This proves (7), including a degenerate turn by continuity. On any fixed compact $s$ interval one also has
$$
 |\partial_s G_j(s,t')|\lesssim_{\rm comp} D_*^{10} a_j(t').         \tag{8}
$$
Indeed integrate the equation twice over a unit interval to bound the initial derivative by the supremum of the function, the bounded-interval supremum of $|Q|$ times this value, and the unit jump. If the jump is in that interval, $a_j(t')$ is bounded below by a compact-set constant by its formula. These estimates include arbitrarily small $|k|/|m|$ without a separation assumption on the angular eigenvalue from the transition in the potential.

## 5. Why the real inverse is retarded

We prove this first for a smooth source of compact support in $t,s$ and fixed $m$, tested against smooth functions compactly supported in $s$ and smooth in angle. Constants in this section alone can depend arbitrarily on $m$ and the compact sets. No such constants will enter the final estimates.

**Initial Laplace line.** Work on the entire exterior in Boyer–Lindquist time for now. Inverting (1) in time gives a strictly hyperbolic evolution with positive time coefficient
$A=P^2-\sin^2\theta$, a purely imaginary first time coefficient $-2im(P/x-1)$ in the equation with leading term $-A u_{tt}$, and zeroth order radial term $m^2/x^2-1/4$. Here $u$ denotes the rescaled time field. The coordinate radial speed in $s$ is bounded by $(P^2-1)^{-1/2}$ by the principal part at fixed $m$ (also the maximum over angles). Thus finite-time support stays in bounded $s$. Multiplication by $\overline{u_t}$ and taking real parts gives at most exponential growth for the energy
$$
 \int (A|u_t|^2+|u_s|^2+|\nabla_{\mathbb S^2}u|^2+A|u|^2)\,ds\,d\sigma .
$$
Indeed $(1+x^{-2})/A$ is bounded, the imaginary first time term drops out, and the remaining lower terms are bounded by a constant times this energy plus the squared source norm. This proves existence of the Fourier–Laplace transform of the forward solution for $\Im w$ sufficiently large, in the space controlling $u_s,\nabla u,Pu$ in square integral. Integration by parts gives (1).

**Continuation on bounded frequency sets.** We explain the angular decomposition for complex frequencies to avoid any assumption of real orthogonality there. Fix $m$ and a bounded disk in $w$. The perturbation of the round angular operator is bounded by a disk-dependent constant. For all large $j$, circles of radius $j/2$ about $j(j+1)+1/4$ give holomorphic rank-one projections $P_j(w)$ with norm difference $O(1/j)$ from the unperturbed projections, by the resolvent series on the circles and homotopy. The remaining finite cluster is enclosed by a contour in the gaps with rank equal to the remaining number of indices, by the same argument. These projections exhaust the space. Indeed the map from the unperturbed high subspace sending each unit basis vector to its projected vector differs from inclusion by norm at most $(\sum_{j\ge J}O(j^{-2}))^{1/2}<1/2$ for sufficiently large $J$. Its range is a graph over that subspace. The finite cluster range intersects it trivially by the projection identities and has the complementary dimension. This also gives bounded coordinate maps locally in $w$. All high eigenvalues differ from the unperturbed values by a bounded amount by the resolvent series outside the spectral disks.

For an isolated scalar angular parameter, the two end solutions of §2 give a holomorphic inverse kernel on compact $s$ intervals when $W\ne0$. In the open half-plane this holds at every eigenvalue by (5). A finite angular block needs no choice of branches. Locally integrate the scalar kernel with independent parameter $C$ times $(C-H(w))^{-1}dC/(2\pi i)$ on small positively oriented circles enclosing its spectrum where the kernel is holomorphic throughout the enclosed disks. This gives the matrix inverse in (1) by the resolvent identity, including at Jordan blocks. Equivalently one differentiates the scalar kernel finitely many times in $C$ on a triangular block. Uniqueness for a homogeneous block decaying at the ends follows successively on the triangular system. On the initial Laplace line the square-integrable solution therefore agrees with these inverses, since the growing end solution is excluded by the norm there.

Here is a uniform local bound for high $j$ throughout the bounded disk in the upper half-plane, including approach to either threshold. Keep a real log interval containing source and test supports with room to spare. Outside it deform $s$ to $s+i\alpha(s)$ with $\alpha=0$ on the interval and constant on each far end. Take
$$
 \alpha_{\rm right}=\pi/2-\arg w,\qquad
 \alpha_{\rm left}=\arg k-\pi/2,
$$
using fixed length smooth transitions with $|\alpha'|\le1/2$. Put $p=1+i\alpha'$. The weak form of the negative radial operator on this contour has integrand
$$
 p^{-1}|u'|^2+p(C-S^2)|u|^2 .
$$
On the transitions $S$ stays bounded uniformly. On the right $S=i|w|e^s+O(1)$ and on the left $S=i|k|e^{-s}+O(1)$. Consequently its real part controls the integral of $|u'|^2+(j^2+|w|^2e^{2s}+|k|^2 e^{-2s})|u|^2$ up to a positive constant for sufficiently large $j$. This integration by parts applies directly to the continued outgoing solution since the source is supported on the unchanged portion and (2) decays on the deformed ends. Thus the inverse on the compact interval has square-integral operator norm $O(j^{-2})$. The bound is independent of proximity to $wk=0$. The angular projections are uniformly bounded, so the high sum converges locally uniformly in these pairings. It is continuous up to ordinary real frequencies by §2. This proves holomorphic continuation throughout the open half-plane, and identifies the trace away from the thresholds with (3).

**Low angular indices near a threshold.** Near a real point the finitely many remaining angular projections are individually holomorphic and bounded by simplicity. On the line rotated in §3 one has for a point source of unit derivative jump, with both source and observation coordinates on that line,
$$
 \eta\int (|u'|^2+\tfrac14 |u|^2)\,ds
 \le |w|\,|u(s_{\rm source})|,\qquad \eta=\Im w>0.
$$
This follows by (5) and integration on the two sides of the jump. The one-dimensional Sobolev bound gives $|G|\lesssim |w|/\eta$ on this line. On a fixed compact interval the first derivatives in either variable and the mixed derivative on the ordered side satisfy the same bound. Indeed apply the homogeneous equation on unit intervals moving the smaller variable left or the larger right, and apply it again to the other variable. This argument uses only bounded coefficients on an enlarged compact interval, also at equality by one-sided limits. To transfer the estimate to real log coordinates, continue the ordered product in (3) separately in both arguments through the vertical displacements $-i\theta_*$. The two fundamental transfer matrices are uniformly bounded on these compact paths, so the bound persists.

On the vertical approach to $w=0$ this is already $O(1)$. For the vertical approach $w=m/2+i\eta$, $m\ne0$, (5) gives a strictly positive uniform lower bound for $\Im(\bar w Q)$ on every fixed compact interval, because $k=2i\eta$ and $c\Im z$ stays bounded below there. Thus on a sufficiently enlarged compact interval the squared integral of the point-source solution is at most a constant times its value in modulus at the source. A solution of $u''=-Qu$ on a unit interval with bounded $Q$ has both endpoint data bounded by a constant times its square-integral norm. For example subtract the twice integrated forcing and use equivalence of norms for affine functions. Use either side of the source, then the same two-variable argument. This gives $O(1)$ for the kernel on real compact intervals on this vertical approach as well.

**Passage to the boundary.** For large $|\Re w|$ and $0<\eta\le\eta_0$ fixed above, the imaginary part of $S^2-H(w)$ on the real radial line is
$$
 2\eta[(\Re w)A-m(P/x-1)].
$$
It has one sign and magnitude at least $\eta|\Re w|A$ for $|\Re w|$ sufficiently large at fixed $m$. Integration against the solution gives a bound $O((\eta|\Re w|)^{-1})$ for the inverse between compact intervals in square-integral norm. This calculation is justified first for finite sums of the invariant angular blocks, whose outgoing radial functions decay at both ends, then by approximating the source by its block projections for each fixed $w$. No uniform bound for those complex projections at large $w$ is required.

For any fixed spatial test, let $g(w)$ be the resulting transform pairing, including the compact smooth source. Choose $\eta_0$ above the exponential growth bound on the initial Laplace line. On the strip $0<\eta\le\eta_0$, it is $O(\eta^{-1})$ locally and $O_p((1+|\Re w|)^{-p}/\eta)$ at infinity for every $p$, by time integration by parts in the source. The ordinary real values are locally integrable by (7) and the high angular bound. We give the boundary argument since point masses would invalidate the estimates.

On each finite interval a holomorphic primitive $g_1$ grows at most as $1+|\log\eta|$ by vertical integration, and a second primitive $g_2$ extends continuously to the real axis by the same argument, uniformly on compact intervals. The distributional boundary value is $(g_2|_{\mathbb R})''$. Off the exceptional points $g_1$ has continuous boundary values whose tangential derivative is the ordinary $g$. Since the latter is integrable near each exceptional point, the two one-sided limits of $g_1$ exist. Their difference is zero. Indeed $g$ is bounded on the vertical through that point, so $g_1$ there has a finite limit. For a direct justification that this rules out a jump, center the point at zero. In the upper half-disk Cauchy's formula for $g_1$ holds with its boundary values on the diameter. By (7) the real $g$ grows at worst as a fixed power of $1+|\log|t||$ near zero for the finitely many low indices, and the high sum is bounded. Apply Cauchy's formula on a half-annulus of inner radius $\epsilon$ with its straight sides already on the boundary away from zero. On the inner semicircle the integral of $|g_1|$ is $O(\epsilon(1+|\log\epsilon|))$ by the bound in terms of $\eta=\epsilon\sin\theta$, which suffices for fixed interior evaluation. On the diameter $g_1$ differs from its two limiting constants by $O(|t|(1+|\log |t||)^p)$ for some $p$. Their jump would therefore produce a nonzero logarithmic divergence at $i\eta$ in Cauchy's formula, whereas the remainders give bounded integrals. This proves equality of limits. By continuity of $g_2$ its boundary second derivative is precisely the ordinary $g$, with no point term.

The boundary convergence holds also against rapidly decreasing tests. On unit intervals at large real part choose the two primitives with initial values zero at height $\eta_0$. The same bounds for $g_2$ there decrease faster than any power, and a smooth partition into translates permits summation after two integrations by parts. For a compactly supported smooth time test, its Fourier factor with the opposite sign is rapidly decreasing on the strip. Cauchy's theorem first between positive heights and then the boundary convergence identify its pairing on the initial inversion line with the real inverse Fourier pairing. This proves the retarded assertion. It was established separately for every fixed $m$ solely to identify the solution.

## 6. Frequency variation without angular gap assumptions

Write $L=1+|\log\rho|$. For use at the output define
$$
 K_j(s,t')=(1+x)x^{-1/2}e^{iwh(x)+im/x}G_j(s,t').
$$
By (7),
$$
 |K_j|\lesssim N^{10}L^8\rho^{-1/2},                              \tag{9}
$$
since $(\sqrt x+1/\sqrt x)a_j(s)\le 2\sqrt{B/\rho}$. There are two different estimates needed for the variation.

First let $0<\delta<1/4$, $\rho\ge\delta$, and restrict **only the input** to $\delta\le e^{t'}\le1/\delta$. At the actual $C_j$ hold $C$ fixed while differentiating the scalar kernel. We claim
$$
 |\partial_w K_j|_{C\ {\rm fixed}}\lesssim (N/\delta)^{60} .       \tag{10}
$$
Here are details with spare powers. Write $R=N/\delta$, take left and right endpoints where the corresponding $Z=B/\delta$, and freeze their positions for this differentiation. The input is strictly between them. The interval length is $O(R)$ and $x,1/x\lesssim R^6$ throughout. There $|S|\lesssim R^5$, $|Q_w|\lesssim R^{11}$ and $|G|\lesssim R^8$. At either endpoint the outgoing condition is $u'=d_\pm u$ with $d_\pm=f_\pm'/f_\pm$. We have $|d_\pm|\lesssim R^5$ and $|\partial_w d_\pm|\lesssim R^{16}$. Indeed by (2) these are up to sign
$-1/2+i\epsilon Z+2iw+Z b_Z/b$ for the logarithmic derivative, with $|Z_w|\le 2Z/\delta$. Use (4) and the differential equation for $b$ to bound $b_{ZZ}$ by $O(N^2/Z)$.

Differentiate the Green equation on the frozen interval. The derivative has source $-Q_w G$ and endpoint discrepancies $d_\pm' G$ in the outgoing conditions, where here $d_\pm'$ denotes the frequency derivative. Green's identity therefore bounds the derivative at an interior point by
$$
 \int |G(s,l)Q_w(l)G(l,t')|\,dl+
 \sum_{l\ {\rm endpoint}} |G(s,l)|\,|\partial_w d_\pm(l)|\,|G(l,t')|.
$$
This is $O(R^{32})$, also at the endpoints by continuity. Existence of the derivative follows from the end integral equations and finite interval propagation with nonzero Wronskian. The output weight and differentiation of its phase on this interval cost at most $O(R^{10})$ together.

Beyond either endpoint use $G(s,t')=G(l,t') f_\pm(s)/f_\pm(l)$. In the left tail the phase of the numerator in (2) plus $wh+m/x$ is $2w\log|k|$. On the right it is $2w\log|w|+2w/x+m/x$. Thus its frequency derivative is $O(R^2)$, even with no bound on the output radius or its reciprocal. The denominator phase derivative is $O(R^7)$ with position frozen. The weighted amplitude of the ratio is bounded by $O(R^4)$ since on the left the power ratio is $\sqrt{x/e^l}$ and on the right it is $\sqrt{e^l/x}$. Differentiating the $b$ factors costs at most $O(R^4)$ relatively by (4). This proves (10).

Second, for distinct indices $i,j$ in the same azimuthal subspace,
$$
 \frac{G_i(s,t')-G_j(s,t')}{C_i-C_j}
       =\int_{\mathbb R} G_i(s,l)G_j(l,t')\,dl .                    \tag{11}
$$
This follows by subtracting the two equations and integrating their Wronskian. The end terms vanish since the leading outgoing logarithmic oscillations are identical, the amplitudes have product $O(Z^{-1})$ and the leading $O(Z)$ pieces of the logarithmic derivatives cancel by (4). The diagonal version with $\partial_C G_j$ follows by the same proof and continuity in $C$ at fixed nonexceptional $w$, with tail bounds locally uniform in $C$. By (7), (9) and Cauchy–Schwarz the right side, multiplied by the output factor of $K$, is bounded by
$$
 C_{\rm abs}\rho^{-1/2} L^{17} N_i^{11} N_j^{9},\qquad N_i=10+i+|w| .   \tag{12}
$$

For a smooth angular input $v$ at a fixed radial point the differentiated operator $\sum_j K_j P_j$ has the fixed-$C$ term (10) on each diagonal and, in the $Y_i,Y_j$ basis, the divided difference of $K$ times $\langle Y_i,H'(w)Y_j\rangle$, with the diagonal interpreted as above. Indeed differentiating the eigenvalue equation gives $C_j'=\langle Y_j,H'Y_j\rangle$ and the component of $Y_j'$ along $Y_i$ is $\langle Y_i,H'Y_j\rangle/(C_j-C_i)$ for $i\ne j$. Adding the two projection terms gives the stated difference. These operations are legitimate locally at every ordinary real frequency. For fixed $m$ and bounded $w$, all sufficiently large $j$ have gaps growing linearly by the bounded perturbation estimate. The remaining simple eigenvalues have a local positive gap. Thus for smooth inputs one may differentiate the series locally, for example by the projection contour formula for high indices and the bounds above. The following **uniform** bounds after combination do not use those local gaps.

In round Sobolev norms, $\|Y_i\|_{H^q}\lesssim_q N_i^q$ for integers $q\ge0$, by induction using the angular equation and the smooth potential with all derivatives $O_q(N_i^2)$, followed by interpolation. Thus $\sup|Y_i|\lesssim N_i^2$. Put $T=1+H(w)+10(1+w^2)$. Its eigenvalues are comparable to $N_i^2$. For the lower bound use $C_i\ge i(i+1)+1/4-2|mw|$ and $|m|\le i$. Applying $T^{10}$ to $(2w\sin^2\theta-2m)Y_j$ gives
$$
 |\langle Y_i,H'Y_j\rangle|\lesssim N_i^{-20}N_j^{21},
$$
by the product rule and the just established Sobolev bounds. In particular the sum over $i$ in (12) with the output eigenfunction costs at most a constant times $N_j^{30}\rho^{-1/2}L^{17}$. This absolute estimate is also a justification for recombining the off-diagonal terms (locally before combination one can use the large-index gaps and rapid angular decrease).

## 7. The data, summation and inversion

Choose a smooth stationary-time cutoff $\chi(v_0)$ zero for $v_0\le0$ and one for $v_0\ge1$. Apply the preceding analysis with
$F=\Sigma[\Box_g,\chi]\psi$. We detail the size of the source needed. With $\widetilde F$ denoting the Fourier transform in $v_0$ in the regular angular coordinates, for $q=0,1$ we have
$$
 |\langle Y_j,\partial_w^q\widetilde F_m(w,x)\rangle|
 \lesssim D(1+x)^{-8} N^{-240}.                                    \tag{13}
$$
To see regularity directly, substitution into the expression in §2 gives
$$
 \Sigma\Box_g=-[(x+2)^2-\sin^2\theta]\partial_{v_0}^2+
 4(x+1)\partial_{v_0}\partial_x+2\partial_x\partial_{\phi_0}
 +2\partial_{v_0}+\partial_x(x^2\partial_x)+\Delta_{\mathbb S^2}.
$$
In particular $F$ is a linear combination of the field and first derivatives on the fixed strip with smooth coefficients growing at most quadratically, as is seen by substitution of $v_0,\phi_0$ in the operator in §2 (the singular squares cancel). On the strip all regular coordinate derivatives of the field up to order 260, using round angular derivatives, are bounded by $C D(1+x)^{-16}$. We recall the finite-time estimate in some detail. On bounded radius use smooth charts across the horizon and a finite covering of the domain of dependence, with local spacelike Cauchy estimates and Sobolev embedding. One may extend the data across the horizon with a bounded finite-order extension in a collar, by a linear combination of reflections $f(-jx)$ with coefficients matching derivatives at zero by a Vandermonde system. The exterior future is independent of this extension. At large $x$ localize to radial shells of width one enlarged by a fixed amount for finite propagation. In asymptotically Cartesian spatial coordinates built with radius $r$ and regular angles, the metric and its inverse have bounded derivatives and uniform hyperbolicity there, by the Kerr expression. Use the three rotation fields and $\partial_x,\partial_{v_0}$ as commutators. To spell out uniformity, each spatial field has bounded derivatives of positive order on these shells, its coefficients grow at most linearly, and iterated rotations and radial derivatives of the metric coefficients are bounded (in these coordinates the coefficients are smooth functions of $1/r$ and direction near $1/r=0$). Repeated commutators of the wave operator with these fields are therefore order at most two with bounded coefficients and bounded Cartesian derivatives. In the commuted equations each such operator acts on a word with at least one fewer field. Second Cartesian derivatives of these shorter words are controlled by first derivatives of words one longer, using the decomposition of Cartesian derivatives into the radial derivative and $r^{-1}$ times rotations with smooth directional coefficients, and time is itself in the list. The ordinary first-order energy inequality summed over words through order 264 thus closes by Gronwall. Initial time derivatives are obtained recursively from the equation, since the time coefficient is bounded away from zero, and conversion of the normal derivative uses smooth bounded coefficients in this frame. The Cartesian volume costs at most a factor $O(1+x)$ in norm relative to $d\mu$. Local Cartesian Sobolev embedding using two more derivatives than the required pointwise order now gives the stated bound. This argument also gives the strip estimates on a fixed compact spacelike deformation, by a smooth spacelike foliation from it to a later stationary slice, or local Cauchy estimates on that compact slab. On the asymptotic end the same shell proof applies to a uniformly regular spacelike graph with bounded time displacement and bounded derivatives in the stated frame by going to a common later slice.

For (13) apply $T^{120}$ to the angular input. Each term after expansion has at most 240 angular differentiations and powers of $w$ and $m$ whose total order together with the differentiations is at most 240. Replace the powers by time integration by parts and azimuthal differentiation, also for the input $iv_0 F$. This proves (13). In Boyer–Lindquist variables the coefficient gains only the unit phase $e^{-iw(2\log x-2/x)-im/x}$. Its derivative additionally costs $O(\delta^{-2})$ on the restricted input interval of §6.

First multiply the source by a smooth radial cutoff with values in $[0,1]$ supported away from both ends. Section 5 applies. In (1) the coefficient bound is multiplied by $\sqrt x$. Put $b_1(s)=\sqrt x(1+x)^{-8}$. Its integral in $ds$ is finite, and that off $\delta\le x\le1/\delta$ is $O(\sqrt\delta)$. We will use only these bounds on the input, so all estimates are independent of the radial cutoff.

For each $m,j,w$ the output in square-integral norm in $s$ and angle is at most
$C D N^{-240}D_*^9$ by (7), and the corresponding norm for first derivatives on a fixed annulus is at most $C_{\rm ann}D N^{-240}D_*^{12}$ by (8), the angular Sobolev bound and the time Fourier factor. Conversion to regular derivatives on the annulus uses bounded coefficients. These estimates are summable even by the triangle inequality in $m,j$ after taking the square-integral norm in $w$. Indeed $D_*\le NL$, and $L$ has bounded moments of each fixed order on every unit interval uniformly in $m$ (there are just the two possible logarithmic singularities). By Plancherel and $|u|^2 ds=|\widehat\psi_m|^2 dx$ this proves the asserted integrated estimate for the forced field. Time translations depending on $x$ and angular rotations preserve the full time integrals.

For pointwise decay, Fourier invert in $\tau,\phi_0$ using $K$ from §6. By (9) and (13) the weighted output integrand at a point in angle for each $m,j$ is bounded by
$$
                 C D N^{-228}L^8\rho^{-1/2} .                        \tag{14}
$$
This is absolutely summable and integrable uniformly in the output position. For each $m$ remove $\rho<2\delta$ by a smooth cutoff which equals one for $\rho\ge2\delta$, zero for $\rho\le\delta$, with derivative $O(\delta^{-1})$, for instance a product in $w$ and $k$. The removed part costs at most $C D\delta^{1/4}$ after summation by integration of (14). Removing the input radii outside $[\delta,1/\delta]$ costs $O(D\sqrt\delta)$ by the integral bound for $b_1$.

The remaining amplitude, summed in the angular expansion, has integrable first $w$ derivative of norm at most $C D\delta^{-100}$ after summation in $m$. Explicitly, the fixed-$C$ term with the output eigenfunction is bounded by $C N^{62}\delta^{-60}$ times the input coefficient, the combined projection and eigenvalue terms by $C N^{30}\delta^{-1/2}L^{17}$ per input index, and the input and cutoff derivatives by (9), (13) with the additional $O(\delta^{-2})$ cost. Integrating $b_1$ and summing $N^{-240}$ times these powers gives the claimed bound. Integration by parts in $w$ therefore gives
$$
 (1+x)|\psi_{\rm forced}|\lesssim D(\delta^{1/4}+|\tau|^{-1}\delta^{-100}).
$$
Take $\delta=|\tau|^{-1/200}$ when this is less than $1/4$ and otherwise use (14) with an enlarged constant. This implies the displayed rate in §1.

Finally let the radial cutoffs increase to one. On any compact exterior spacetime set the retarded solutions eventually agree with $\chi\psi$ if the cutoffs equal one on successively larger compact radial intervals. Indeed the source is confined to the fixed regular time strip. As $v_0$ is a future time coordinate the retarded solutions vanish for $v_0\le0$. Cauchy uniqueness on the part of the causal past above $v_0=0$ therefore applies whenever the sources agree there. From arbitrarily large radius the travel time to that set tends to infinity by the asymptotically flat speed bound. From $x\downarrow0$ the Boyer–Lindquist source time $v_0-2\log x+2/x$ tends to positive infinity, and $t$ is a time function outside. For a compact radial cutoff the absolutely convergent field inversion represents the smooth retarded solution by uniqueness of its Fourier coefficients, since the equation commutes with rotation. Fatou's lemma gives the integrated bound and the pointwise estimate passes directly, including by continuity at $x=0$ at each fixed regular time. On $0\le v_0\le1$ use the strip estimates, since there $|\tau|\lesssim 1+x+|\log(2+x)|$. This proves the theorem.

## 8. Choice of the slice

For precision we give two ways to transfer the statement. A slice which is a smooth graph $v_0=g(x,\theta,\phi_0)$ on the end can use the time $q=v_0-g$ wherever its translates form a spacelike foliation. If it is such a graph everywhere, assume uniform spacelikeness in the asymptotically flat frame, with bounded positive-order derivatives of $g$ in that frame, and $|g|\le (1-\varepsilon)x+C$ at large radius for some $\varepsilon>0$. This includes the usual asymptotically flat slices. The last bound also follows on the end from uniform spacelikeness and asymptotic flatness by integrating the bound on $g_x$. Use the initial data in graph coordinates, and integrate on $q\ge0$. The theorem holds with weight exponent 640 in place of 20 and the same number of derivatives. The weight 20 still suffices if all positive-order radial and round angular derivatives of $g$ are bounded, for example for $g=2\log x-2/x$ on the end.

Here are the changes to the proof. Use the cutoff $\chi(q)$ and the same regular-coordinate operator for the analysis after the cutoff. In the strip the field has bounds through order 260 in Cartesian space and regular time, with weight 636 in the general graph case. Indeed use the uniform shell energy proof in $(q,\text{Cartesian space})$ with Cartesian commutators and bounded coefficient derivatives. For the smaller weight case use the rotation proof of §7, since the coefficients in graph time also have bounded derivatives under the rotation and radial fields. For the larger weight case converting to round derivatives at fixed $v_0$ loses at most a factor $C(1+x)$ per derivative by the chain rule. The same bound holds for each derivative of the cutoff. The commutator and (13) thus use at most 244 such factors including the quadratic coefficients and the extra $v_0$ for one frequency derivative. For the smaller weight case the extra $v_0$ costs at most $C(1+x)$ and the other factors are as in §7. At a fixed spatial point the source time support has length at most one. When differentiating its transform in angle, differentiate the integrand at fixed $v_0$ on the entire time axis before estimating on this moving interval. This proves (13) in both cases. The past of a compact exterior set can only meet the source strip at bounded radius since the inward travel time from $x$ in $v_0$ is at least $(1-o(1))x$, by asymptotic flatness. Near the horizon the argument in §7 is unchanged. On $0\le q\le1$, $|\tau|\lesssim1+x$, and throughout $|q-\tau|\lesssim1+x$. This gives both decay statements with $q$ in place of $v_0$ in the stationary-time estimate.

Compact deformations need not be graphs over the stationary worldlines in the ergoregion. For a regular spacelike Cauchy slice crossing the future horizon with the above end, one may extend the end graph to a reference graph constant on a compact inner region. For instance take a large radius $R$, use a constant inside $R$ and multiply the end height by a cutoff varying from zero to one on $R<x<R e^B$ with derivative bounded by $2/(Bx)$. Take the inner constant zero. The extra gradient is $O(1/B)$, so for large $R,B$ the uniform spacelike margin persists, by convexity of the future timelike covector cone and the uniform asymptotic margin. Translate this graph sufficiently far forward in $v_0$ that it lies to the future of the given slice. On the common end this is a positive time shift. On the compact part one can use the Cauchy property and the time coordinate of the reference graph, bounded on the original slice there. Transfer the data to this translated slice by finite-time Cauchy estimates. On the compact part these are the usual local spacelike estimates on a compact slab, with smooth extensions across the horizon as above. On the end only a fixed duration in graph time is involved. The estimates through order 264 used for (13) require at most 270 derivatives on the initial slice by the same energy proof, including the normal derivative conversion and Sobolev embedding. Thus this transfer uses the original 640 derivative budget by applying the strip proof directly on the enlarged slab. The intervening slab satisfies the field and local integral bounds by the same estimates. Constants can depend on the chosen initial geometry. No symmetry of the data or initial slice is needed.

