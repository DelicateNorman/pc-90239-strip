# Ordering magnetic rectangles and finding the transition to the strip

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Physics Commons PC-90239 — Partial result

Take the Dirichlet ground energy $\lambda(t,B)$ of
$(-i\nabla-B(-y,x)/2)^2$ on the centered rectangle of sides $e^t,e^{-t}$. The energy is even in both parameters by rotation and conjugation; take $t\ge0$, $B>0$. Write
$$
 A=e^{2t},\qquad w=B/A,\qquad G(t,B)=\log(\lambda(t,B)-B).
$$
Here $A$ is the aspect ratio and $w$ is the field after scaling the short side to one. We address Krejčiřík's square conjecture [1], following [2–4].

**Theorem 1 (sharp ordering).** There exist $B_0,C>0$ such that for every $B\ge B_0$ and all $0\le u<v$, putting
$$
 J_B(u,v)=\int_u^v B e^{-2s}\tanh(2s)\,ds ,
$$
we have
$$
 \frac{2}{\pi^2}J_B(u,v)
 < G(v,B)-G(u,B)-\log\frac{\cosh(2v)}{\cosh(2u)}
 \le C J_B(u,v).
$$
The lower coefficient $2/\pi^2$ is best possible even for each such $B$ separately. Thus the ground energy is strictly increasing in aspect ratio over the **whole** half-line, even after shifting by $B$ and dividing by the free Dirichlet ground energy $2\pi^2\cosh(2t)$. Here “free” means zero magnetic field. We give no numerical $B_0$ and do not settle the intermediate fields of the conjecture.

Write $\Omega_A=(-A/2,A/2)\times(-1/2,1/2)$ and let $\Lambda(A,w)=\lambda(t,B)/A$ be the ground energy on $\Omega_A$ at field $w$, by dilation. Let $\phi=\phi_A$ solve $-\Delta\phi=1$ there with zero boundary data and put $M=M_A=\phi_A(0)$. Set
$$
 q=e^{-\pi A/2},\qquad \gamma=wq,\qquad
 h_\gamma(x)=\exp[-16\gamma(\cosh(\pi x)-1)/\pi^3].
$$
Denote by $\tau(\gamma)$ the $L^2(\mathbb R)$ operator norm of the kernel
$$
 \sqrt{h_\gamma(x)}\ \tfrac14 \operatorname{sech}(\pi(x-x')/2)\ \sqrt{h_\gamma(x')}.
$$

**Theorem 2 (transition).** As $A,w\to\infty$ at arbitrary relative rates,
$$
 \Lambda(A,w)-w\ \sim\
 \frac{w^{3/2}e^{-2wM_A}}{\sqrt{\pi}\,\tau(\gamma)} .
$$
Here $\tau(\gamma)\to\tau(0)=1/2$ as $\gamma\downarrow0$, while
$\tau(\gamma)\sim\pi/(8\sqrt{2\gamma})$ as $\gamma\to\infty$. In particular the transition takes place around $A=(2/\pi)\log w$. Keep the **exact** $M_A$ in the exponential.

Our earlier solution [4] compared to the square, and its sharp fixed-shape asymptotics do not allow $A$ to diverge. For Theorem 1 we instead control a shape derivative uniformly, without assuming uniform simplicity at large aspect. For Theorem 2 we need matching constants. A decaying Cauchy kernel, modified near the four corners for the latter calculation, permits both arguments. Related Hardy space methods on smooth domains appear in [5]; see [2,6] for the torsion gauge. No smooth-domain semiclassical asymptotic is used here.

## 1. Uniform geometry

Put $z=x+iy$, $d=A/2-|x|$, $b=1/2-|y|$ and $Z=M-\phi$. Constants in comparisons below are independent of $A\ge1$ and $w\ge2$ unless specified. We have
$$
 c\,b\min(d,1)\le\phi\le C\min(b,d),\quad
 \|\nabla\phi\|_\infty\le C,\quad 0<M_1\le M\le1/8, \tag{1}
$$
$$
 Z\asymp y^2+q(\cosh(\pi x)-1). \tag{2}
$$
Indeed, compare on inscribed unit squares with the product of distances to their four sides (negative Laplacian at most one), choosing the square centered horizontally at the point if possible and slid against the nearer end otherwise. The infinite strip gives the upper barrier $1/8-y^2/2$. On the last unit at each end use $d-d^2/2$ in that end's distance coordinate. This proves the wall bounds, and the gradient bound follows by the interior estimate on balls of radius half the boundary distance.

Reflection in any vertical line between center and right wall gives a strictly larger value in the open cap to its right when evaluated at the reflected point, by harmonic comparison. Likewise for the other directions. Thus the maximum is central; $\phi_x$ is nonpositive and hence strictly negative in the open right half by harmonicity. Hopf's lemma there at zero and the same argument in $y$ give a negative definite central Hessian (the mixed term vanishes). This proves (2) on compact aspect intervals by Taylor expansion and compactness. Continuity in shape, including interior derivatives, follows e.g. from
$$
 D=1/8-y^2/2-\phi
 =\frac4{\pi^3}\sum_{j\ge1,\ j\ {\rm odd}}
 \frac{(-1)^{(j-1)/2}\cos(j\pi y)\cosh(j\pi x)}
 {j^3\cosh(j\pi A/2)}, \tag{3}
$$
the harmonic extension of the end data by cosine expansion [4, §6]; compare the double series in [2, §2].

For large $A$, comparison at the two ends gives $D\asymp q\cos(\pi y)\cosh(\pi x)$, since $1/8-y^2/2$ is comparable to $\cos(\pi y)$ there. For $|y|\ge1/4$, $Z=y^2/2+D-D(0)$ is bounded below by a constant. For $|y|<1/4$ and $|x|$ larger than an absolute constant, $D$ dominates $2D(0)$ and gives (2). On the remaining bounded $x$ interval, (3) gives $D(x,y)-D(x,0)=O(qy^2)$ and $D(x,0)-D(0)\asymp q(\cosh(\pi x)-1)$ by the first term, with the higher modes $O(q^3 x^2)$. This proves (2).

Write $L=1+\log w$, $\ell=\min(1,\gamma^{-1/2})$, $a_*=\sqrt\ell\, w^{-3/4}$. On every slab of horizontal length at most one, for fixed $\alpha>0$,
$$
 \int e^{-\alpha w\phi}\le C_\alpha L/w,\qquad
 \int e^{-\alpha w Z}\le C_\alpha\ell/\sqrt w . \tag{4}
$$
Use (1) and split the end integral at $d=1/w$; use (2) and $\cosh(\pi x)-1\ge\pi^2 x^2/2$ for the second bound. On $|x|\le\ell/8$, $|y|\le 1/(8\sqrt w)$ we have $wZ\le C$.

We also need the rate for $m_t=M_A/A$, the torsion maximum before dilation:
$$
 -m_t'\asymp A^{-1}\min(t,1),\qquad t>0. \tag{5}
$$
The upper bound follows from smooth evenness near zero and (3) away from it, since $A\,dM_A/dA$ is bounded. For the lower bound recall [4, §5]. If $S(v)$ is survival to time $v$ from zero for the unit interval with heat generator $\partial_x^2$, the exit time has Laplace transform $1/\cosh(\sqrt p/2)$ by the elementary boundary ODE. The cosine product identifies the time in law with a sum of independent exponentials of rates $\pi^2(2j+1)^2$, $j\ge0$, with summable means. Their sum has log concave survival: extend survival to be one at negative times and add exponentials one at a time. Adding rate $\nu$ replaces $S(v)$ by
$\nu e^{-\nu v}\int_{-\infty}^v e^{\nu x}S(x)\,dx$. Integrating a positive log concave function $f$ from the left preserves log concavity since $\int_0^\infty f(v-u)/f(v)\,du$ is nondecreasing (the reciprocal log derivative of the integral). Pass to the pointwise limit. Integrating the product heat semigroup and substituting time $v\,\operatorname{sech}(2t)$ gives
$$
 \frac{m_t}{\operatorname{sech}(2t)}
 =\int_0^\infty S((1+s)v)S((1-s)v)\,dv,\qquad s=\tanh(2t).
$$
The integrand is even log concave in $s$, hence nonincreasing for $s\ge0$. Thus $-m_t'\ge 2m_t\tanh(2t)$ and (1) suffices.

## 2. A local inverse on long rectangles

Use the gauge $w(\phi_y,-\phi_x)$, allowed by (1) and simple connectivity (the curl is $w$; for fixed parameters the gauge difference has a primitive with bounded gradient). Put $\partial,\bar\partial=(\partial_x\mp i\partial_y)/2$. Factor the magnetic form by completing the square in the two covariant momenta, whose commutator is $iw$. Substituting $u=e^{w\phi}v$ gives
$$
 \Lambda-w=\inf_{0\ne v\in H^1_0(\Omega_A)}
 \frac{4\int e^{2w\phi}|\bar\partial v|^2}{\int e^{2w\phi}|v|^2}>0 . \tag{6}
$$
Indeed the shifted form is the squared norm of $-2i e^{w\phi}\bar\partial v$ by integration by parts and density. Use $4\|\bar\partial v\|^2=\|\nabla v\|^2$ and Poincaré for positivity at fixed parameters.

Let $\mathcal C$ have kernel
$$
 k(z-\zeta),\qquad k(z)=\frac1{2\sinh(\pi z/2)} .
$$
It has the Cauchy singularity $1/(\pi z)$, and the difference is holomorphic on $|\operatorname{Im}z|<2$. Thus $\mathcal C\bar\partial v=v$ for $v\in H^1_0$, by the fundamental solution on zero extensions and integration by parts. Also $\bar\partial\mathcal C=I$ inside. On $L^2(\Omega_A)$ put
$$
 K=e^{-w Z}\mathcal C e^{-w\phi},\quad
 P=\operatorname{proj}_{e^{w\phi}\bar\partial H^1_0},\quad N=\|KP\|.
$$
The range defining $P$ is closed by the gradient identity, and its orthogonal complement is $e^{-w\phi}$ times the anti-holomorphic $L^2$ space by testing distributions. On that range the inverse recovers $e^{-wZ}v$. Therefore
$$
 \Lambda-w=4e^{-2wM}/N^2,\qquad
 G=\log(4A)-2Bm_t-2\log N. \tag{7}
$$

We claim
$$
 c a_*\le N\le\|K\|\le C\sqrt L\,a_* \tag{8}
$$
for large $w$. For the lower bound use $v=e^{-z^2}\min(1,w\,\operatorname{dist}(z,\partial\Omega_A))$. The squared norm of $e^{w\phi}\bar\partial v$ is $O(w)$ by (1), horizontal Gaussian integrability and the thickness of the active layer. The squared norm of $e^{-wZ}v$ is at least $c\ell/\sqrt w$ on integrating over the central box after (4).

For the upper bound, choose a small fixed $\epsilon>0$. On $|z-\zeta|\le\epsilon$, $Z(z)+\phi(\zeta)\ge M_1/2$ by (1); Schur's test gives $O(e^{-cw})$ since $1/|z-\zeta|$ is locally integrable. Elsewhere $k$ is bounded by $C_\epsilon e^{-c|\operatorname{Re}(z-\zeta)|}$. Partition at integer horizontal coordinates. The Hilbert–Schmidt bound on any block of output and input slabs $i,j$ is $C e^{-c|i-j|}\sqrt L\,a_*$ by (4). Sum by discrete convolution on $\ell^2$. This also works with any fixed positive fraction of the weight exponents. The diagonal truncations show compactness at every finite $A$.

## 3. The derivative at unbounded aspect

We give details because a shape-dependent remainder, even in a sharp equivalent, need not control monotonicity. We adapt the collar and projection argument of [3] by repeating a bounded cell and using the local inverse of §2. A dot means derivative at $\eta=0$ for
$A_\eta=A e^\eta,\ w_\eta=w e^{-\eta}$, so $B$ stays fixed. Pull operators back unitarily to the original rectangle, with square root Jacobian.

### A deformation

Choose an odd number of equal cells of width $p$ in $[1/2,2]$ partitioning the length, with a central cell centered at zero. On the torus of periods $p,i$ take the mean-zero solution $\Delta g=\delta_0-1/p$. It is real and reflection symmetric; away from fixed small disks about the lattice all derivatives are uniformly bounded. For instance subtract a fixed cutoff logarithmic fundamental solution near zero and solve for the smooth remainder by Fourier series on the rescaled unit torus, with uniformly elliptic multipliers. Put
$$
 W_0(z)=(z+\bar z+4p\partial g(z))/2.
$$
This is holomorphic off the lattice, with additive periods $p,0$ respectively, and commutes with both axial reflections. Hence on the central cell it has real component $\pm p/2$ on vertical edges and imaginary component zero on horizontal ones. Multiply there by a smooth radial cutoff zero for $|z|\le1/16$ and one for $|z|\ge1/8$. Extend with the same additive periods to get $W$. Then
$$
 F_\eta(z)=z+(e^\eta-1)W(z)
$$
maps onto $\Omega_{A_\eta}$ for small $|\eta|$ independent of $A$. Indeed positive-order spatial derivatives of $W$ are uniformly bounded, giving bi-Lipschitz control by closeness of the derivative to the identity, and the boundary maps onto the target boundary. The nonconformal part is supported at a uniform positive distance from every outer wall. We will use
$$
 |\operatorname{Im}W|\le C|y|,\quad
 |\operatorname{Re}W|\le C|x|,\quad
 |\operatorname{Re}W\mp A/2|\le C d
$$
with the last sign chosen for the nearer end.

### Two different weight estimates

Write $U_\eta=\phi_{A_\eta}\circ F_\eta$, $Z_\eta=M_{A_\eta}-U_\eta$. We claim
$$
 |\dot U|\le C\phi,\qquad
 w|\dot Z|\le C L(1+w Z). \tag{9}
$$
For each $A$ these pullbacks are smooth in parameter in $H^1$ by coercivity and smooth inversion in the pulled-back Dirichlet equation. On interior compact sets this holds also in $C^k$ by interior estimates. In a fixed wall collar $-\Delta U_\eta=\det DF_\eta$ by conformality. Elsewhere at zero, differentiating the pulled-back equation bounds $-\Delta\dot U$ uniformly: the terms involve bounded derivatives of $W$ of orders one and two, and bounded first and second derivatives of $\phi$ away from the walls by (1) and interior estimates. Thus comparison with $\phi$ gives the first bound. This reasoning also gives parameter smoothness in uniform norm for each fixed rectangle by applying the fixed Dirichlet inverse to $-\Delta U_\eta$; the collar formula avoids any corner differentiation.

For $A$ bounded, $|\dot Z|\le C Z$ by interior Taylor expansion at zero using symmetry, then (2) elsewhere. Now let $A$ be large. The $y^2/2$ term in $Z$ costs $O(y^2)$ under deformation. For $|x|\le1$, the differentiated difference $D(F_\eta(z);A_\eta)-D(0;A_\eta)$ costs $O((1+A)q(x^2+y^2))$ by (3) and the two symmetries: its parameter derivative vanishes at zero and has second spatial derivatives of order $O((1+A)q)$ there and throughout this region. For $|x|\ge1$, $d\ge1$, the cost is $O((1+d)e^{-\pi d})$. Indeed write each hyperbolic ratio as
$$
 (e^{-j\pi d}+e^{-j\pi(A-d)})/(1+e^{-j\pi A}).
$$
The derivatives of the two distances are bounded by a constant times the respective distances, so the series gives the stated estimate including the center term. For $d<1$, use the first bound of (9) and boundedness of $\dot M$; $Z$ is bounded below there for large $A$. In the central and outer estimates with $A$ and $d$ respectively, if the length in question is $\le 4L$, use (2); otherwise the exponentially small term times $w$ is bounded. This proves (9).

Under unitary pullback, $K$ has the two weights from (9) with $w_\eta$, two square root Jacobians and the kernel $k(F_\eta(z)-F_\eta(\zeta))$. Its derivative satisfies
$$
 \|\dot K\|\le C L^{3/2} a_* . \tag{10}
$$
Indeed the weight derivatives cost $O(L)$ on giving up half the exponential decay. The derivative on $k$ costs at most $C/|z-\zeta|$ near zero and still decays exponentially away in horizontal separation, by the Lipschitz bound on $W$. Use (8)'s block argument. The kernels are differentiable in norm by uniform diagonal truncation for fixed parameters, using the same integrable singularity also for derivatives locally in $\eta$.

### Moving the range

We prove
$$
 \|\dot P\|\le C L . \tag{11}
$$
First $\mathcal C$ and $S_0=\partial\mathcal C$ are uniformly bounded on $L^2$. For the first use Schur. For the second, on each unit slab and its neighbors use the plane Cauchy kernel plus a smooth correction with bounded derivatives. The plane derivative has norm one on zero extensions by the Fourier multiplier $\widehat\partial/\widehat{\bar\partial}$ of modulus one (equivalently the derivative norm identity by cutoff at infinity). Sum the other blocks with the exponential decay of $k'$. This gives in particular local $H^1$ regularity of $\mathcal C f$ for $L^2$ inputs.

For holomorphic $h\in L^2(\Omega_A)$ and $\beta_\eta=\bar\partial F_\eta/\partial F_\eta$, put
$$
 b_\eta=(I-\beta_\eta S_0)^{-1}(\beta_\eta\partial h),
 \qquad T_\eta h=h+\mathcal C b_\eta .
$$
The coefficients vanish outside a set separated from the boundary, where the derivative of $h$ is controlled in $L^2$ by $C\|h\|_2$ by disk estimates and integration. Thus the Neumann series for small $|\eta|$ applies, $b_\eta$ has the same support restriction, and $\|\dot b\|_2\le C\|h\|_2$. The functions $T_\eta h$ are exactly the pullbacks of holomorphic functions: they solve $\bar\partial H=\beta_\eta\partial H$, equivalent by the chain rule and distributional holomorphy to that assertion. Conversely for any such pullback $H$, $b=\bar\partial H$ is supported away from the walls and in $L^2$; subtract $\mathcal C b$ to get a holomorphic $h$, then solve for $b$ as above.

Put $Q_\eta h=\sqrt{\det DF_\eta}\, e^{-w_\eta U_\eta}T_\eta h$. The conjugate of its range is the pulled-back orthogonal complement defining $I-P_\eta$. To estimate its derivative start with
$$
 \|h\|_2\le C\sqrt w\|Q_0 h\|_2,\qquad
 \|e^{-w\phi}\mathcal C\dot b\|_2\le C\sqrt{L/w}\|h\|_2 . \tag{12}
$$
For the first, Green's identity on $\{\phi>\delta\}$ with test $\phi-\delta$ and subharmonic $|h|^2$ gives
$\int_{\phi>\delta}|h|^2\le\int_{\phi=\delta}|h|^2|\nabla\phi|\,ds$
for regular $\delta>0$. Integrate to $1/w$, use coarea and (1), and use $e^{-w\phi}\ge e^{-1}$ on that layer. For the second, in a narrow wall collar separated from the support of $\dot b$ use the block estimate of §2 with just the wall mass from (4), counting the unweighted input volume per slab as at most one. Outside the collar use (1) and boundedness of $\mathcal C$.

The remaining differentiated multiplier is bounded by $C(1+w\phi)e^{-w\phi}$ by (9). Split at $w\phi=4L$: below this level the relative cost is $O(L)$, above it use (12) and exponential decay. Thus $\|\dot Qh\|\le C L\|Q_0 h\|$. Normalize the columns by setting $Y_\eta=Q_\eta(Q_0^*Q_0)^{-1/2}$, possible by (12). Then $Y_0$ is an isometry and $\|\dot Y\|\le C L$. Differentiating $Y_\eta(Y_\eta^*Y_\eta)^{-1}Y_\eta^*$ proves (11) after conjugation and complementation. All maps here are smooth in norm locally at fixed parameters by the series and the uniform-norm smoothness above.

## 4. Ordering, including the two ends of the shape range

On every compact $t$ interval $G$ is locally Lipschitz, e.g. by pulling the magnetic form onto the square where it is the sum of fixed nonnegative directional forms with coefficients $e^{\mp 2t}$ [1], then using positivity of the shift. From (7)–(11) the norm difference inequality gives, almost everywhere for large $w$,
$$
 \partial_t G=-2B m_t'+O(L^{3/2}). \tag{13}
$$
Indeed $\partial_t=2\partial_\eta$ and $\|\partial_\eta(KP)\|\le C L^{3/2}a_*$ at the base point. To see the margin for the sharp coefficient, set
$$
 D_B(t)=\frac{\partial_t G-2\tanh(2t)}{w\tanh(2t)} .
$$
By §1,
$$
 4M_1\le4M_A\le\frac{-2B m_t'}{w\tanh(2t)}\le C,\qquad
 4M_1\ge1/4>2/\pi^2,
$$
using (5) and comparison with the inscribed disk of radius $1/2$ for the square. For $t\ge t_0$, any fixed $t_0>0$, (13) thus gives $2/\pi^2<D_B(t)\le C$ almost everywhere as soon as $w$ is sufficiently large.

### Vanishing distortion

For clarity we include the near-square argument of [3, gap.md] in our scaling. On $|t|\le t_0$ for small fixed $t_0$, allow $A$ slightly below one in the formulas; the uniform estimates persist locally by the same proofs (in (1) use a smaller inscribed square and a slightly smaller positive lower bound on $M$). Here $w\asymp B$, $a_*\asymp B^{-1}$, with constants allowed to depend on $t_0$. In (9) the stronger bounds $|\partial_\eta^i U|\le C\phi$, $|\partial_\eta^i Z|\le C Z$ hold at the base point for $i=1,2$. Indeed differentiate the conformal collar and interior equations as before, using compactness in aspect for interior regularity, and use the nondegenerate central Hessian. The Neumann series gives the same support and $L^2$ control for $b''$ as for $\dot b$. Derivatives falling twice on the multiplier cost $C(1+w\phi)^2 e^{-w\phi}$, and for a derivative on both multiplier and $T$ one uses (12) with half the wall exponent in its second bound. Thus $\|\partial_\eta^i P\|\le C L^i$ for $i=1,2$ by the normalized projection formula. Both differentiated $K$ bounds are $C\sqrt L/B$, absorbing weight polynomials and using the linear vanishing of deformed-coordinate differences at the diagonal for each derivative.

Set $T=BKP$. It has norm bounded below and derivative bounds $C L^{i+1/2}$ for $i=0,1,2$. Its second singular value is $O(\sqrt{L/B})$: in $K$, restrict to a fixed small output disk at zero and a separated input wall collar, losing exponentially little by (1)–(2) and Schur. Replace $k(z-\zeta)$ there by $k(-\zeta)$, giving rank at most one. The $O(|z|)$ error gains $B^{-1/2}$ in the Hilbert–Schmidt estimate by Gaussian integration; then project and multiply by $B$.

Hence the largest eigenvalue $\nu$ of $T^*T$ is simple and uniformly separated. Its first derivative in $t$ is $O(L^2)$ and second derivative $O(L^4)$: the first two operator derivatives are $O(L^2)$ and $O(L^3)$; a local unit eigenvector from the isolated spectral projection in perpendicular phase has first derivative bounded by the first operator derivative divided by the gap, by differentiating its equation. Differentiate the eigenvalue expectation. Since $\nu$ is bounded below, $(\log\nu)''=O(L^4)$. By (7),
$G+2Bm_t=\log(4AB^2)-\log\nu$ is even. Therefore
$$
 \partial_t G=-2Bm_t'+O(t(1+\log B)^4)\qquad(0<t\le t_0).
$$
Dividing the error by $w\tanh(2t)$ gives $o(1)$ uniformly. Thus the same strict lower and uniform upper bounds on $D_B$ hold here for large $B$.

### Bounded effective field

Choose a fixed $W$ large enough for (13) and the ensuing comparison on $w\ge W,\ t\ge t_0$. Take $W>1$. In this subsection only, write $v=w^2$ for the squared field variable and $E_B(v)=w\lambda(t,B)/B=\Lambda(B/w,w)$. In Landau gauge, scaling the horizontal coordinate to length one, this is the infimum on unit Dirichlet vectors on the square of
$$
 \|\partial_y u\|^2+v\|(-i\partial_x/B+y)u\|^2 .
$$
In particular $E_B$ is concave. With $\mu(w)$ the first Dirichlet energy of $-\partial_y^2+y^2$ on $|y|<\sqrt w/2$, we have [4, (5)]
$$
 w\mu(w)\le E_B(w^2)\le w\mu(w)+\pi^2 w^2/B^2 . \tag{14}
$$
For the lower bound extend by zero horizontally and use Fourier transformation. For each shifted quadratic potential in the transverse direction, the symmetric decreasing rearrangement of the modulus about the well minimizes the potential integral by layer cake and does not increase kinetic energy by one-dimensional rearrangement; it fits the interval of the original length centered there. Rescale. For the upper bound take the centered transverse ground state times the first longitudinal cosine.

The oscillator energy satisfies $\mu>1$ by the ground transform with $e^{-y^2/2}$, and $\mu'<0$. Indeed the ground state is simple and smooth in the parameter after scaling to a fixed interval. Differentiating its equation and the endpoint conditions, then integrating against the normalized eigenfunction, gives the negative sum of the squared endpoint slopes times $1/(4\sqrt w)$; neither slope vanishes by ODE uniqueness. By (14), $E_B$ converges uniformly on every compact positive interval to $\sqrt v\,\mu(\sqrt v)$. Both one-sided derivatives converge uniformly there too: squeeze them by the two secants of fixed small step on a slightly larger compact interval, pass to the uniform limit, then take the step to zero. Thus on compact positive $w$ intervals
$$
 \partial_t G=2\frac{E_B(v)-2v E_B'(v)}{E_B(v)-w}
 \ \longrightarrow\ \frac{-2w\mu'(w)}{\mu(w)-1}>0 \tag{15}
$$
uniformly for either choice of slope, reversing sides in $v$. On $1\le w\le W$ it follows that $D_B$ converges uniformly as $B\to\infty$ to
$$
 2\mathcal L'(w),\qquad \mathcal L(w)=-\log(w(\mu(w)-1)),
$$
since $\tanh(2t)\to1$. We claim $\mathcal L'(w)>1/\pi^2$ for every $w>0$.

Indeed, by the integral representation proved in §5 below,
$\mathcal L=2\log\|V_w\|-\log4$. This is strictly convex on $[0,\infty)$: at any interior interpolation point take a maximizing pair of nonnegative unit vectors for the operator norm (compact positive-kernel operator, take absolute values). For this fixed pair the pairing at the interpolation point is strictly smaller than the weighted geometric mean of the endpoint pairings by strict Hölder, since $y^2-x^2$ cannot be constant on a set of positive area in the integration triangle. Bound the endpoint pairings by the respective norms. At zero use
$w\mu(w)=\pi^2+O(w^2)$ by rescaling and the first cosine trial. Thus $\mathcal L'(0+)=1/\pi^2$, proving the claim. Smoothness now gives a strict uniform margin and a finite upper bound on the compact interval.

Finally $E_B(0)=\pi^2$ and the product of first cosines gives
$$
 E_B(v)\le\pi^2+c_B v,\qquad
 c_B=\tfrac1{12}-\tfrac1{2\pi^2}+\tfrac{\pi^2}{B^2}.
$$
Thus $0\le E_B'\le c_B$ and $E_B-v E_B'\ge\pi^2$ by concavity. This gives strict increase of the unnormalized energy wherever $w^2 c_B<\pi^2$ even without a large-field restriction. For the sharp bound take $B$ large enough that $(2\pi^2+1)c_B<1$, possible since $1/12-1/(2\pi^2)<1/30$. Then on $0<w\le1$,
$$
 \frac{\partial_t G-2}{w}
 =\frac{2(1-2wE_B')}{E_B-w}
 \ge\frac{2(1-2wc_B)}{\pi^2+c_B w^2-w}>\frac{2}{\pi^2}.
$$
The left side is uniformly bounded above by $2/(\pi^2-1)$ and tends to $2/\pi^2$ as $w\downarrow0$. Since $2-2\tanh(2t)=4w^2/(B^2+w^2)$, this proves $2/\pi^2<D_B\le C$ here too, and $D_B\to2/\pi^2$ as $t\to\infty$ for fixed large $B$. Integrating the almost-everywhere bounds proves Theorem 1, with sharpness by taking $v=u+1$ and $u\to\infty$.

There is also a direct check of sharpness, valid for any fixed $B>0$. The cosine bound and $E_B\ge\pi^2$ imply
$$
 G(t,B)-\log\cosh(2t)=\log\frac{2(E_B(w^2)-w)}{1+(w/B)^2}
 =\log(2\pi^2)-w/\pi^2+O_B(w^2).
$$
Over $[u,u+1]$ the leading increment is $(w_u-w_{u+1})/\pi^2$, with $w_s=B e^{-2s}$. Meanwhile $J_B(u,u+1)\sim(w_u-w_{u+1})/2$.

## 5. The limiting norm

We now prove Theorem 2 independently of the shape derivative estimates. Use the unitary Fourier transform with phase $e^{-ix\xi}$. For entire $f$ whose transform on the real line is smooth and compactly supported, put
$$
 H(f)=\int_{\mathbb R}\big(|f(x+i/2)|^2+|f(x-i/2)|^2\big)\,dx
 =\int 2\cosh(\xi)|\widehat f(\xi)|^2\,d\xi.
$$
Then
$$
 \sup_{f\ne0}\frac{\int h_\gamma |f|^2}{H(f)}=\tau(\gamma),
 \qquad
 \sup_{f\ne0}\frac{|f(0)|^2}{H(f)}=\frac14. \tag{16}
$$
In the first quotient the numerator is on the real line. Indeed put $g=\sqrt{2\cosh\xi}\,\widehat f$, ranging over a dense set in $L^2$. The map from $g$ to $\sqrt{h_\gamma}f$ times its adjoint gives the kernel in the theorem, since
$$
 \frac{1}{2\pi}\int \frac{e^{ix\xi}}{2\cosh\xi}\,d\xi
 =\tfrac14\operatorname{sech}(\pi x/2)
$$
by a contour shift by $i\pi$ past the single pole at $i\pi/2$. Evaluation uses the same identity at zero.

At zero parameter the Fourier multiplier has norm $1/2$, and (16) gives convergence to it from the right by testing each fixed $f$. For finite positive parameter $\tau$ is continuous by Hilbert–Schmidt convergence. As $\gamma\to\infty$, dilate $x=\ell X$. The unitarily rescaled kernel divided by $\ell$ converges in Hilbert–Schmidt norm to
$$
 \tfrac14 \sqrt{h_*(X)h_*(X')},\qquad h_*(X)=e^{-8X^2/\pi},
$$
by Gaussian domination. Its norm is $\tfrac14\int h_*=\pi/(8\sqrt2)$, proving the endpoint assertion.

Pass along any sequence $A,w\to\infty$ on which $\gamma\to g\in[0,\infty]$. For finite $g$ use $x=X$; for infinite $g$ use $x=\ell X$. Denote the scale in these two conventions by $r$ ($1$ or $\ell$), its limit by $r_0$, and the respective limiting weights by $h=h_g$ or $h_*$. Set
$$
 \tau_*=\lim \tau(\gamma)/r=
 \left\|\tfrac14\sqrt{h(X)h(X')}\operatorname{sech}(\pi r_0(X-X')/2)\right\| .
$$
With $y=Y/\sqrt w$,
$$
 e^{-2w Z(rX,Y/\sqrt w)}\ \to\ h(X)e^{-Y^2}. \tag{17}
$$
To see this, on bounded $X,Y$ the tail $j\ge3$ of $D(x,y)-D(0)$ in (3) is $O(q^3(x^2+y^2))$. The first term is
$$
 \frac{8q}{\pi^3(1+q^2)}(\cosh(\pi x)-1)+O(q y^2).
$$
Since $\gamma r^2$ stays bounded the errors vanish after multiplication by $w$. For $g>0$ including infinity, (2) gives a bound $C e^{-c(X^2+Y^2)}$ on the left of (17) throughout the scaled domain, with constants allowed to depend on the limiting regime.

### The trial direction

Take $v=f(z)(1-e^{-2w\phi})$ in (6) with $f$ as in (16). Integration by parts gives
$$
 2w\int |f|^2|\nabla\phi|^2e^{-2w\phi}
 =\int_{\partial\Omega_A}|f|^2(-\partial_n\phi)\,ds+
 \int_{\Omega_A} e^{-2w\phi}
 (\nabla |f|^2\cdot\nabla\phi-|f|^2).
$$
One may cut off small disks about the corners using (1). The second term tends to zero by domination: $f$ and its derivatives decay faster than any power horizontally, uniformly on the closed strip by Fourier inversion, and $\phi$ converges locally to the strip torsion. The flux term tends to $H(f)/2$ by (1), (3) and convergence of the normal derivative on bounded horizontal segments. The numerator of (6), which is $2w$ times the displayed left side, is therefore asymptotic to $w H(f)$.

Multiply the denominator of (6) by $e^{-2wM}\sqrt w/r$. It converges by (17) to
$\sqrt\pi\int h(X)|f(r_0 X)|^2\,dX$; for $g=0$ use decay of $f$ in $X$ and (2) in $Y$. Optimizing **after** taking limits, using only tests with positive limiting denominator, yields by (16)
$$
 \limsup\frac{(\Lambda-w)e^{2wM}r}{w^{3/2}}\le\frac1{\sqrt\pi\,\tau_*}. \tag{18}
$$

### The lower bound when $g=0$

By (14), $\Lambda-w\ge w(\mu(w)-1)$. For completeness [4, §6] gives
$$
 w(\mu(w)-1)=4/\|V_w\|^2,\qquad
 V_w f(x)=\int_x^1 e^{w(y^2-x^2)/8}f(y)\,dy,\quad 0<x<1.
$$
Indeed conjugate by the oscillator ground Gaussian in the Rayleigh quotient, take the even sector and rescale the half interval to unit length. This gives $4/w$ times the minimum derivative quotient with weight $e^{-w x^2/4}$ and value zero only at the right end. Invert that derivative from the right in the weighted norm. Extending the kernel to the whole unit square changes the norm by at most one (on the added triangle the kernel is bounded by one). The squared norm of the resulting rank-one kernel is
$$
 \int_0^1 e^{-w x^2/4}dx\ \int_0^1 e^{w y^2/4}dy
 \sim 2\sqrt\pi\,w^{-3/2}e^{w/4}
$$
by scaling $x$ by $1/\sqrt w$ and $1-y$ by $1/w$. Since $w(1/8-M)=O(\gamma)\to0$, this gives the reverse of (18) in this case.

## 6. Matching the constant by a corrected inverse

Let $g>0$, including infinity. We need the upper bound
$$
 \limsup\frac{w^{3/2}}r N^2\le4\sqrt\pi\,\tau_* . \tag{19}
$$
A crude estimate of the end slabs could lose $\log w$, which cannot simply be absorbed in $A$ for arbitrary joint limits. On outputs $z$ in
$D_0=\{|y|\le1/4,\ d\ge1\}$ replace $k(z-\zeta)$ in $K$ by
$$
 k(z-\zeta)\frac{\chi(\zeta)}{\chi(z)},\qquad
 \chi(z)=\prod_{c\ {\rm corner}}\tanh((z-c)/2).
$$
This is valid on the input range in (7): for fixed output the difference is holomorphic in $\zeta$ (the diagonal pole cancels), and its integral against $\bar\partial v$ vanishes. Equivalently apply the inverse to $\chi v$ and divide by $\chi(z)$. The multiplier is bounded on the closed rectangle, bounded away from zero on $D_0$ and tends to one locally on the closed strip. Moreover on end slabs $|\chi|^2\le C(d^2+b^2)$ by its simple corner zeros. Thus on **every** unit slab
$$
 w\int |\chi|^2 e^{-2w\phi}\le C, \tag{20}
$$
by (1): in an end slab integrate $w d^2 e^{-c w d b}$ first in $b$ and the term with $b^2$ first in $d$. Away from the ends just integrate in $b$.

Discard outputs outside $D_0$ in the unmodified part, and truncate the modified kernel by $|z-\zeta|>\epsilon$ with the $\epsilon$ of §2 decreased below $1/8$. This costs $O(e^{-cw})$ in operator norm by (2) and the diagonal estimate, using also the uniform integrability of the absolute strip kernel. Call the resulting unprojected operator $R$. Thus $N\le\|R\|+O(e^{-cw})$, with negligible error since $r\ge w^{-1/2}$. Write
$$
 R(z,\zeta)=e^{-wZ(z)}a(z,\zeta)\chi(\zeta)e^{-w\phi(\zeta)},
 \qquad
 a(z,\zeta)=\mathbf 1_{D_0}(z)\mathbf 1_{|z-\zeta|>\epsilon}
 \frac{k(z-\zeta)}{\chi(z)}
$$
with value zero off the indicated set. The input Gram integral
$$
 I(z,z')=w\int a(z,\zeta)\overline{a(z',\zeta)}
 |\chi(\zeta)|^2e^{-2w\phi(\zeta)}\,d\zeta
$$
is uniformly bounded, by (20), exponential horizontal decay after truncation and Cauchy–Schwarz.

For fixed scaled outputs $z=rX+iY/\sqrt w$, $z'=rX'+iY'/\sqrt w$, the limit of $I$ is
$$
 \sum_{\pm}\int_{\mathbb R} k(r_0X-u\pm i/2)
 \overline{k(r_0X'-u\pm i/2)}\,du
 =\operatorname{sech}(\pi r_0(X-X')/2). \tag{21}
$$
Indeed distant input slabs contribute uniformly little by (20). On bounded horizontal intervals, substitute $b=s/w$ at each horizontal wall. Then $2w\phi\to s$ by (3) and convergence of the normal derivative uniformly near those segments; (1) supplies domination by $C e^{-cs}$. The truncation is inactive in the limit, and $\int_0^\infty e^{-s}ds=1$. For the identity use convolution multipliers (Fourier integrals without the unitary prefactor). The kernels $k(x\pm i)=\mp i\operatorname{sech}(\pi x/2)/2$ have multipliers $\mp i\operatorname{sech}\xi$ by the transform in §5. Shifting back to $\pm i/2$ multiplies them by $e^{\pm\xi/2}$ respectively. The sum of squared moduli is $2\operatorname{sech}\xi$, as required.

Finally rescale $RR^*$ unitarily in the output coordinates of (17), extending the rescaled operator by zero on the rest of the plane. Its kernel after multiplication by $w^{3/2}/r$ is
$$
 e^{-w Z(z)-w Z(z')} I(z,z'),
$$
since the output area element has factor $r/\sqrt w$. By (17), (20)–(21) this converges in Hilbert–Schmidt norm by Gaussian domination. The limit is the tensor product of the rank-one kernel $e^{-(Y^2+Y'^2)/2}$ of norm $\sqrt\pi$ with the kernel defining $4\tau_*$. Hence (19), giving the reverse of (18) by (7). Every sequence has a subsequence with such an extended parameter limit, so the claimed equivalent holds throughout the joint limit. This completes Theorem 2.

## Sources

1. D. Krejčiřík, [Is the optimal magnetic rectangle a square?](https://arxiv.org/pdf/2508.16152v1), Conjecture 1 and §§2–5.
2. V. Lotoreichik and L. Morin, [On shape optimization with large magnetic fields in two dimensions](https://arxiv.org/pdf/2509.08412v1), Theorems 2 and 5 and §3.
3. X. Zhang and Z. Cui, [PC-90239 proposal #2388](https://github.com/OpenRSI-Foundation/physics-commons/issues/2388), [materials](https://github.com/DelicateNorman/magnetic-rectangles/tree/d74a3248dd02b5730115c4dae19b0c41bd8d3701), especially collar.md, inverse.md, projection.md and gap.md.
4. X. Zhang and Z. Cui, [PC-90239 solution #2663](https://github.com/OpenRSI-Foundation/physics-commons/issues/2663), [fixed proof](https://github.com/DelicateNorman/pc-90239/blob/8ce4d799c3b4fec5f3d89378b82e6bc72dfc8f35/submission/proof.md), §§3–6.
5. J.-M. Barbaroux, L. Le Treust, N. Raymond and E. Stockmeyer, [On the semiclassical spectrum of the Dirichlet-Pauli operator](https://arxiv.org/pdf/1810.03344v2), Theorem 1.3, Remark 1.10 and §§3, 5.
6. B. Helffer and M. Persson Sundqvist, [On the semi-classical analysis of the groundstate energy of the Dirichlet Pauli operator](https://arxiv.org/pdf/1605.04193v2), torsion gauge.
