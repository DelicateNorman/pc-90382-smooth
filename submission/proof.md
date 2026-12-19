# When sixfold symmetry costs information

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Partial result for [PC-90382](https://github.com/OpenRSI-Foundation/physics-commons/issues/3403).

## 1. Results

On the disk $|k|\le1$ with $d\lambda=d^2k/\pi$ take a measurable complex pupil $|P|=1$ a.e., with $g(0)=0$ for $g(x)=\int P(k)e^{ik\cdot x}d\lambda$. At the six vertices of a regular hexagon of radius $a>0$ and at its center use rates $m_j(x)=1/4+|g(x+r_j)|^2$, total $S$ and probabilities $p_j=m_j/S$. The score $J$ is the smaller eigenvalue of $\sum_j\nabla p_j\nabla p_j^t/p_j$ at zero. Write $A(a)$ for its supremum. For $B(a)$ restrict to a single sector (any of the six): under rotation of the argument by $\pi/3$ the pupil acquires the constant factor $e^{im\pi/3}$.

**Theorem 1.** The first loss radius satisfies
$$
 \boxed{1.05\ \le\ a_*=\inf\{a>0:A(a)>B(a)\}\ <\ 1.461593}.
$$
Through 1.05 the only maximizers are the two sector optimizers of §2 up to phase. At $1.461593$ we certify $A-B>1.8\cdot10^{-8}$. We do not assume monotonicity. The gap is still wider than the requested 0.01.

**Theorem 2.** For every fixed radius the unrestricted supremum is unchanged if one requires a smooth, single-valued real phase, even one vanishing near the center and boundary of the pupil disk. More generally, one can prescribe any integer winding on the punctured disk. Darkness remains exact. This is a statement about suprema, not necessarily attainment under additional regularity. See §11 for an exact finite-moment result.

**Dependence.** We proposed the problem and gave $[0.002,1.6)$ in [#3403](https://github.com/OpenRSI-Foundation/physics-commons/issues/3403). We build on [Yu and Qian #3541](https://github.com/OpenRSI-Foundation/physics-commons/issues/3541) (sector support and two scalar tests), [our correction #3567](https://github.com/OpenRSI-Foundation/physics-commons/issues/3567), [Yaoyao Qian #3563](https://github.com/OpenRSI-Foundation/physics-commons/issues/3563) (three-vortex witness at 1.4617) and [our review #3571](https://github.com/OpenRSI-Foundation/physics-commons/issues/3571). The resulting earlier bracket was $[1,1.4617)$. We retain the field and tangent moments separately, bound one directional coefficient instead of the full residual there, adapt the mean penalty, keep three frequency rows and certify the upper witness at a smaller radius. The two computations below are standalone.

\newpage

# 2. Sector support

Use $d\mu=3r^2dr\,d\theta/(2\pi)$, $e=e^{i\phi}$ for the vertex angles, and $\mathbb E$ for uniform vertex average. Set $s=4a^2/9$, $j_0=192a^2/567$. Use field moments
$$
 g=ia f/3,\qquad \partial_{\rm rad}g=i g_r/3,\qquad
 \partial_{\rm tan}g=-g_t/3
$$
in the positively oriented moving frame. At each vertex the three moments are sums of $e^{im\phi}\int P L_m\,d\mu$, where
$$
 L_m=\sum_{\substack{n\equiv m\bmod 6,\ j\ge0\\ l=|n|+2j\ge1}}
 i^{|n|-1}e^{-in\theta}
 \frac{(-1)^j(ar)^{l-1}}{2^{l-1}j!(|n|+j)!}(1,l,n).
 \tag{1}
$$
Expand the plane wave using the two complex exponentials of the angular difference, remove the constant by darkness and differentiate. The absolute sum of order $l$ for any component is at most $2(ar)^{l-1}/(l-1)!$. For $a\le a_0$ the tail after order $N$ is at most $4a_0^N/N!$ when $2a_0<N+1$.

The intensity gradient is the complex vector $(2a/9)e\{\mathrm{Re}(\bar f g_r)-i\mathrm{Im}(\bar f g_t)\}$. Differentiation gives
$$
 I=\frac1S\sum_j\frac{\nabla m_j\nabla m_j^t}{m_j}
       -\frac{\nabla S\nabla S^t}{S^2}.
$$
In a sector all vertex intensities coincide and the gradients rotate. Choose phase so that $f=x\ge0$ at the first vertex. Then $J/j_0=(y^2+b^2)/D(x)^2$, where $y=\mathrm{Re}\,g_r$, $b=-\mathrm{Im}\,g_t$ and
$$
 D(x)=\sqrt{x^{-2}+13s/7+6s^2x^2/7}.
$$
At $x=0$ the score is zero. The function $D$ is convex by taking the Euclidean norm of nonnegative convex components.

\newpage

## The support point of Yu and Qian

Write $(f_1,g_1,h_1)=e^{i\theta}L_1$. For $0\le\lambda_0\le2$ put
$$
 K=g_1+\lambda_0 f_1,\quad p_*=\bar K/|K|,\quad P_*=e^{i\theta}p_*,
 \quad (X,Y,Z)=\int p_*(f_1,g_1,h_1)\,d\mu .
$$
The moments are real by reflection. Here we use the elementary series estimates of [#3541, §2](https://github.com/hmyuuu/OP/blob/330beb6a7c149d3250b0ec7230dca38044f18a4c/problems/PC-090382-minflux-sixfold-symmetry-bounds/proof.md), independent of the correction to its §3. Up to $a=1.471$ the principal terms are $f_0,g_0,f_0$, with $f_0=1-z^2/8+z^4/192-\cdots$, $g_0=(zf_0)'$ at $z=ar$. They satisfy $f_0>.72$, $g_0>.30$ and $f_0-g_0\ge .20 z^2$ by alternating truncation. The nonprincipal absolute sums are bounded by $(.003,.015,.015)(z/1.471)^4$. This follows by summing (1) at 1.471 through order 24 and using the tail bound. In particular $\mathrm{Re}(\bar g_1 f_1)>0$, $|g_1|>|h_1-f_1|$, and
$|p_*-1|\le .053r^4$ by the derivative bound for normalization along the segment from the principal part to $K$.

For a sector-1 competitor and $c^2+d^2=1$,
$$
 cy+db+\lambda_0 x
 \le\int|c g_1+\lambda_0 f_1+id(h_1-f_1)|\,d\mu
 \le H_*:=\int |K|\,d\mu .
 \tag{2}
$$
Subtracting $f_1$ uses the real field gauge. For the last step use weighted Cauchy–Schwarz with weight $|K|$. The cross term with $id$ vanishes by reflection. The difference of the squared integrands, original minus trial, then contributes
$(1-c^2)(|g_1|^2-|h_1-f_1|^2)+2(1-c)\lambda_0\mathrm{Re}(\bar g_1 f_1)$ divided by $|K|$.

We have $X,Z\ge Y$ by the principal difference and the alias bounds, and $X\le1.003$. As in #3541 one has $X>.84$, $Y>.55$: integrate the principal lower polynomials through degree six and subtract $(3/11)(.053^2/2+.053\cdot .015)$ using the zero mean of the aliases. Set
$$
 u=\frac{sX^2}{1+sX^2},\quad v=\frac{6sX^2}{7+6sX^2},
 \quad \tau=1-u-v,\quad \lambda_0=\tau Y/X.
$$
The last equation has a fixed point by continuity since $sX^2<1$. At this choice $XD'(X)/D(X)=-\tau$, so the tangent gives $YD(x)/D(X)\ge H_*-\lambda_0 x$. Thus (2) proves sector optimality. Equality forces $c=1$ and pointwise phase alignment. Reflection gives sector 5.

\newpage

# 3. Comparing with the main modes

For sectors $0,2,3$ the bounds of [#3541 §2](https://github.com/hmyuuu/OP/blob/330beb6a7c149d3250b0ec7230dca38044f18a4c/problems/PC-090382-minflux-sixfold-symmetry-bounds/proof.md) on $J/j_0$ are respectively $.063156,.055079,.003859$. To reproduce, sum absolute terms of (1) through order 24 with multipliers $1,l,|n-m|$, radial factor $3/(l+2)$ at 1.471 and error $16(1.471)^{24}/24!$ each. For $n=0,l=2$ replace the first two contributions by $3a/16,3a/8$ using darkness (subtract $ia/(4r)$ in the first and twice this in the second). Use squared first bound times the sum of squares of the other two. Sector 4 follows by reflection. Thus $B/j_0=Y^2/D(X)^2>.07$ by §2 and monotonicity of $1/D$ for $sx^2<1$.

For $0<a\le1.05$ define the six-sample arrays
$$
 x=f/X,\quad y=g_r/Y,\quad z=g_t/Y,\qquad
 q=|x|^2,\quad W=1-u+uq,\quad D_*=1-v+v\mathbb E q,
$$
$$
 V=e\{\mathrm{Re}(\bar x y)-i\mathrm{Im}(\bar x z)\}.
$$
Use $|b|_T^2=|b|^2$ or $|b|_D^2=2(\mathrm{Im}\,b)^2$, writing $\langle\cdot,\cdot\rangle_i$ for real polarization. Half-trace and a directional quotient give
$$
 D_* J/B\le\mathbb E\frac{|V|_i^2}{W}
       -\frac{|\mathbb E V|_i^2}{\mathbb E W+(1-u)/6},\quad i=T,D.
 \tag{3}
$$
Indeed the outer rates are $(1+sX^2)W/4$, $S=(7+6sX^2)D_*/4$, and the center gives the extra $(1-u)/6$ in the denominator.

Take the probability measure $d\nu=|K|d\mu/H_*$. Its rotation invariance gives orthogonal character spaces. Project $P$ onto the orthogonal pair $P_*,\bar P_*$. Up to reflection, phase and choice of coordinate axes the projected moments are
$$
 x_M=y_M=\alpha e+\beta\bar e,\qquad
 z_M=\rho(\alpha e-\beta\bar e),\quad \rho=Z/Y,\qquad \alpha\ge\beta\ge0.
 \tag{4}
$$
The two phases of the coefficients are a common phase plus opposite offsets; rotating the output coordinates permits the same offset in all six angles. Frequencies differing by six then agree up to a unit factor. We use this fact without presuming continuous rotation invariance. The ratio in (4) differs from $X/Y$ as explained in [#3567](https://github.com/OpenRSI-Foundation/physics-commons/issues/3567).

\newpage

# 4. Moment bounds and their verification

Write
$$
 d=\alpha^2+\beta^2,\quad p=\alpha\beta,\quad t=\sqrt{1-d},
 \quad s_0=\sqrt d,\quad w=\sqrt{d+2p},\quad n_0=\sqrt{d-2p}.
$$
The other odd-sector components $O$ and all even components $L$ of the pupil have $L^2(\nu)$ norms $th,tk$ with $0\le h\le1$ and $k^2=1-h^2$ (here $h$ is a scalar). This follows from unit norm. Use $x_j,y_j,z_j$ for upper bounds on the three sample coefficient norms per unit pupil norm in sector of absolute index $j$, excluding the main components. Use $U,V_b,R$ as upper bounds on $u,v,\rho$ with $R\ge\rho\ge1$.

In a residual sector $\sigma=\pm1$, denote the sample coefficients by $x',y',z'$. By projection,
$$
 y'=-\tau x',\quad
 |x'|\le x_1\|O_\sigma\|_\nu,\qquad
 |z'-\sigma\rho x'|\le\epsilon\|O_\sigma\|_\nu.
$$
Indeed $(y+\tau x)/(1+\tau)$ in sector 1 is the coefficient along $P_*$ by §2, and the conjugate gives the other case. Use $y_1=x_1$, $z_1=R x_1+\epsilon$. In even sectors we also bound the norm of $y-.32x$ by $y_j$, thus that of $y-bx$ by $y_j$ throughout $0\le b\le .32$.

For $0\le q_0\le1$ use the following additional bounds on functional norms. The symbols $x,y,z$ in this table are single Fourier coefficients.

| Bound | Sector | Combination |
|:---|:---:|:---|
| $A_0(q_0)$ | 0 | $y+(1+\rho-5q_0u)x\pm z$ |
| $L_0(q_0)$ | 0 | $y+(1-\rho-2q_0u)x\pm z$ |
| $A_2(q_0)$ | 2 | $y+(1-\rho-5q_0u)x+z$ |
| $L_2(q_0)$ | 2 | $y+(1+\rho-2q_0u)x-z$ |
| $J_4$ | 2 | Sum of norms for $y+(1\pm\rho-2q_0u)x\pm z$ with matching signs |

Sector $-2$ reverses the tangential sign. Sector 0 has identical bounds for either sign by reflection. Use linear interpolation between endpoint bounds by convexity; $J_4$ uses a constant ceiling for both endpoints. The interpolated bounds are decreasing.

\newpage

## Two sets of ceilings

Here are the results of **lower.py** in units of $10^{-4}$. Within each row of the last four entries the arguments are 0 then 1.

| Bound | $[0,.98]$ | $[.98,1.05]$ |
|:---|---:|---:|
| $U,V_b,R$ | 2704, 2410, 11742 | 2934, 2625, 12033 |
| $x_0,y_0,z_0$ | 2638, 5875, 3 | 2777, 6280, 4 |
| $x_1,\epsilon$ | 675, 20 | 706, 27 |
| $x_2,y_2,z_2$ | 2012, 4457, 4717 | 2143, 4815, 5156 |
| $x_3,y_3,z_3$ | 403, 1375, 1417 | 461, 1603, 1662 |
| $J_4$ | 14414 | 15625 |
| $A_0$ | 11608, 8107 | 12396, 8339 |
| $A_2$ | 8850, 6281 | 9541, 6457 |
| $L_0$ | 5466, 4146 | 5734, 4144 |
| $L_2$ | 4325, 3260 | 4484, 3238 |

Use $(\kappa,\eta,\gamma)=(0,0,0)$ in the first range and $(.24,.25,.15)$ in the second. They satisfy $\kappa\le\sqrt{uv}$, $\eta\le u$ and $\gamma\le\rho-1$. On the second range the calculation checks $u>.25$, $v>.235$ and $\rho>1.15$ throughout.

**How to reconstruct the table.** Use total order 14 of (1), with tail below $10^{-10}$. The field and derivative alias sums in sector 1 are bounded by $.0007(ar)^4$ and $.0035(ar)^4$, by summing at 1.05 and dividing out the fourth power. Thus $|p_*-1|\le.01r^4$ by normalization as in §2. Integrate the principal terms with $r^j\mapsto3/(j+3)$ and widen by $.00012$. This encloses both $X,Z$ in the same interval, and $Y$ in the radial one, since the change costs at most $.01^2/2+.01\cdot .0035(1.05)^4+10^{-10}$. The separate correction needed in $\epsilon$ uses
$$
 |\rho-X/Y|\le .01\cdot .0042(1.05)^4(3/11)/.55<.00003.
$$
Here the zero angular mean cancels the direct term in $h_1-f_1$.

\newpage

# 5. A penalty adapted to the main projection

**Table verification continued.** Use radius intervals of lengths $.01,.002$ respectively and 120, 240 equal radial subintervals. For a functional with kernel $F$ in $\mu$, Cauchy–Schwarz bounds its squared norm by the integral of $|F|^2 H_*/|K|$ in $\mu$. Use as denominator lower bound
$$
 g_0^{[14]}+\lambda_0 f_0^{[14]}
       -(.0035+.0007\lambda_0)(ar)^4-10^{-9},
$$
where superscripts denote principal truncations. The resulting weight is below 9. Integrate against $3\,dr$ using the squared Fourier coefficients of $rF$ and upper sums. At $n=0$, after stripping $i^{-1}$ and before normalizing, add $.175a,.336a$ to the field and radial coefficients of the kernels multiplied by $r$. Darkness permits adding constants in disk measure. For $x_1$ use $(x-y)/(1+\tau)$; for $\epsilon$ start with $z-(X/Y)x$ on sector 1, so that the multiplier is $(n-1)/Y$ on the field kernel. Add $.00003x_1$ by §4. Each truncated norm is padded by $10^{-7}$ before this adjustment. This covers the tails by the weight bound, $X,Y>.55$, $\rho<2$ and coefficient sums below 12 before normalization. Take maxima and round up. The extra norms of $y-.32x$ for $j=0,2$ are below the tabulated $y_j$.

**Mean term.** The projection and Parseval give
$$
 \mathbb E q\le q_*:=d+2s_0x_1th+\max_j x_j^2\,t^2 .
$$
Take $\bar C=d/(1-Ut^2)$. For either test below $0\le C\le\bar C\le1$. Choose $0<\lambda^2<1$ satisfying
$$
 \lambda^2\ge\max\left\{1-\frac1{7/6+Uq_* /(1-U)},\ \frac25\bar C\right\}.
 \tag{5}
$$
Now $1-\lambda^2\le (1-u)/(\mathbb E W+(1-u)/6)$. Put $R_C=V-CW e$. Form $\widehat R_C$ by retaining the nonconstant modes and replacing its mean by
$\lambda\mathbb E(V-Cu qe/\lambda^2)$.
Complete the square in (3), using $1/W\le1/(1-u)$ only for the residual. The upper bound becomes
$$
 2C\mathbb E\langle V,e\rangle_i-C^2\mathbb E W|e|_i^2
       +\mathbb E|\widehat R_C|_i^2/(1-u).
 \tag{6}
$$
Indeed $|b-f|_i^2-(1-\lambda^2)|b|_i^2\le\lambda^2|b-f/\lambda^2|_i^2$, with $b=\mathbb E V$, $f=Cu\mathbb E(q e)$.

\newpage

# 6. Odd frequencies and the directional coefficient

Use the vertex root-mean-square norm. Products of the main component with one mode of absolute index 1 or 3 in $O$, and products internal to $O$ or to $L$, contribute to odd frequencies. Call their sum in $R_C$ the odd error. This excludes the main-only expression and background. Define
$$
 \begin{aligned}
 X_L&=(x_0^2+2x_2^2)^{1/2},&X_O&=(2x_1^2+x_3^2)^{1/2},\\
 T_L&=\max_{j=0,2}(y_j^2+z_j^2)^{1/2},&
 T_O(b)&=\max_{j=1,3}((y_j+b x_j)^2+z_j^2)^{1/2},\\
 B_L&=X_L T_L,&H_O&=X_O T_O(U).
 \end{aligned}
$$
These give bounds $t^2 k^2 B_L,t^2 h^2 H_O$ on the two internal terms. Indeed $\|x\|_\infty$ is controlled by the sum of the coefficient magnitudes and Cauchy–Schwarz. The remaining factor is bounded by $(|y-Cux|^2+|z|^2)^{1/2}$ in the vertex norm, by Parseval and §4.

In products with main mode $\sigma=\pm1$ and residual mode $j$ the two frequencies are $1+j-\sigma,1-j+\sigma$. After removing the main amplitude, their coefficients are
$$
 (U_j-V_j)/2,\quad\overline{U_j+V_j}/2,\qquad
 U_j=y+(1-2Cu)x,\quad V_j=z-\sigma\rho x,
 \tag{7}
$$
using the residual mode's coefficients. This follows by expanding the two real bilinear products. For $j=\sigma$ the frequencies coincide at 1. For $j=-\sigma,3$ the pair is $-1,3$ modulo six. Thus define
$$
 \begin{aligned}
 D_o^2=\max\Big\{&((U+V_b)x_1)^2+\epsilon^2,\\
 &\tfrac12\big[((U+V_b)x_1)^2+(2R x_1+\epsilon)^2\\
 &\hspace{18mm}+(x_3+y_3)^2+(z_3+R x_3)^2\big]\Big\}.
 \end{aligned}
$$
The first entry bounds the same-mode coefficient squared per unit norm; the second sums the squared bounds for the other two modes using the parallelogram identity. Cauchy–Schwarz and orthogonality to frequency 1 justify the maximum. Here $|u+v-2Cu|\le U+V_b$. Thus the odd error norm is at most $t M$, where
$$
 M=D_o w h+t(B_L k^2+H_O h^2).
$$

\newpage

## A smaller estimate for just one coefficient

The direction test also needs the $-1$ coefficient of the odd error in $R_{C/2}$. Bounding it by $tM$ loses some of the margin. Use instead $tM_c$ with
$$
 \begin{aligned}
 D_c&=\tfrac12\sqrt{\big[(U+V_b+2R)x_1+\epsilon\big]^2+
               \big[y_3+z_3+(R-1+U)x_3\big]^2},\\
 a_c&=\{x_0(y_2+z_2)+x_2(y_0+z_0)\}/\sqrt2,\\
 b_c&=x_2(y_2+z_2)/2,\qquad B_c=(b_c+\sqrt{b_c^2+a_c^2})/2,\\
 M_c&=D_c w h+t(B_c k^2+H_O h^2).
 \end{aligned}
 \tag{8}
$$

For each main mode the same-index residual contributes nothing at $-1$. The opposite-index residual gives the first bracket in $D_c$ using (7) with $2Cu$ replaced by $Cu$. For $j=3$ and $\sigma=1$ the desired coefficient uses $U_j+V_j$, giving the combination $y+z+(1-\rho-Cu)x$. For $\sigma=-1$ it uses $U_j-V_j$, giving $y-z+(1-\rho-Cu)x$. Both use the smaller factor $\rho-1+Cu$ instead of $1+\rho$. Either choice of representative of frequency 3 only changes an overall phase of the individual coefficient. Cauchy–Schwarz gives the stated $D_c$.

For the self-product of $L$, at this frequency use ordered pairs $(j,l)$ with $j-l=-2$ modulo six. Put $y'=y-Cux/2$. Each term is, up to an offset phase,
$$
 \tfrac12\big[\bar x_l (y'_j-z_j)+\overline{(y'_l+z_l)}x_j\big].
$$
The pairs are $(-2,0),(0,2),(2,-2)$. Let $v_0$ be the pupil norm in mode 0 and $v_2$ the joint norm of the other two. By §4 the first two terms together cost at most $a_c v_0v_2$; the third costs at most $b_c v_2^2$, using twice the product bounded by the sum of squares. The largest eigenvalue of this real quadratic form is $B_c$. Since $v_0^2+v_2^2=t^2 k^2$ this proves (8), retaining the full bound for the self-product of $O$.

\newpage

# 7. Even frequencies

Let $C_0$ be a lower bound on the current $C$, $0\le C_0\le C$. Evaluate $A_j$ at $2C_0/(5\lambda^2)$ and $L_j$ at $C_0$. These arguments lie in the tabulated ranges by (5). Use Euclidean operator norms of the nonnegative matrices
$$
 \mathcal N_T=\tfrac12
 \begin{pmatrix}
 \lambda w A_0&\lambda s_0 A_2\\
 w L_0&s_0 L_2\\
 0&s_0 J_4
 \end{pmatrix},\qquad
 \mathcal N_D=
 \begin{pmatrix}
 \lambda(n_0 A_0+w z_0)/\sqrt2&\lambda s_0 A_2/\sqrt2\\
 w L_0/2&s_0(L_2+J_4)/2
 \end{pmatrix}.
$$
Put $x_b=\max(x_0,x_2)$ and
$$
 Z_b=X_L T_O(0)+X_O T_L+2U X_O x_b/\lambda,\qquad
 N_i=k(\|\mathcal N_i\|+\delta_i Z_b th),\quad
 (\delta_T,\delta_D)=(1,\sqrt2).
$$
The even part of $\widehat R_C$ in (6) has norm at most $t N_i$ in the respective test.

Indeed, first take products between $L$ and $O$. The two terms of the gradient are bounded using supremum and mean-square norms as in §6. Multiplication of the mean by $\lambda$ does not increase these bounds. For the field square the mean multiplier is $1/\lambda$, giving the third term of $Z_b$ by bounding the absolute cross term by $2|x_O||x_L|$. Projection costs at most $\sqrt2$.

For main with $L$ use (7), except that at frequency zero we replace $2Cu$ by $2Cu/\lambda^2$ and multiply by $\lambda$. The matrices act on $(v_0,v_2)$ of joint length $tk$.

* For sector 0 the frequencies are 0 and 2. At zero the two copies of $y+(1+\rho-2Cu/\lambda^2)x$ are conjugated relative to each other, so the imaginary projection has factor $\alpha-\beta$ there and $\alpha+\beta$ for the $z$ term. The bound without $z$ follows by averaging the two signs.
* From sectors $\pm2$ the coefficients at 0 and 2 cost at most $\lambda s_0 A_2 v_2/2$ and $s_0 L_2 v_2/2$ by Cauchy–Schwarz. The remaining pair at $4,-2$ coincides modulo six; sum their bounds using $J_4$. For trace keep this third row separate. For direction the projected frequencies 2 and 4 can overlap, but each separately has equal real and imaginary mean squares. Thus one sums without a further $\sqrt2$. This proves both matrices.

\newpage

# 8. Two tests for strict loss

For the main components,
$$
 q_M=d+p(e^2+e^{-2}),\quad
 V_M=d e+(1+\rho)p e^{-1}+(1-\rho)p e^3 .
$$
Define
$$
 F_b=\max_{j=0,2}x_j(y_j-\kappa x_j),\quad
 G_b=x_3(y_3-\kappa x_3),\quad Q_b=2(F_b k^2+G_b h^2).
$$
First consider $D_*$ minus the first two terms of (6). For trace, substituting the full pupil instead of just its main contribution changes this expression by at least
$$
 -2U(1-C)x_1s_0 th-Ct^2 Q_b.
 \tag{9}
$$
Indeed the varying part is $(v+C^2u)\mathbb E q-2C\mathbb E\mathrm{Re}(\bar x y)$. Only the residuals in $\pm1$ have linear terms; by §4 the coefficient of twice their real field pairing with $x_M$ is $(1-C)(v-Cu)$. Their quadratic cost is nonnegative. For the other sectors retain $v+C^2u\ge2C\kappa$. For a unit component the largest value of $b y_j-\kappa b^2$ on $[0,x_j]$ is at $x_j$ since $y_j>x_j$ and $\kappa\le .24$. This gives (9).

For the direction test, $\langle V,e\rangle_D=\mathrm{Re}(V\bar e-Ve)$ and $|e|_D^2=1-\mathrm{Re}\, e^2$. Thus the additional change is $2C$ times the real part of the error coefficient at $-1$ in $R_{C/2}$, costing at most $2Ct M_c$ by (8).

**Trace test.** Take $C=d/(1-ut^2)$ and $C_0=d/(1-\eta t^2)$. Before the residual subtraction, the main expression is $t^2[1-v+(1-u)C]$. The main residual has no term at 1 and squared norm $2p^2[(1-Cu)^2+\rho^2]$. Using $(1-u)C\ge(1-U)\bar C$, $C\le\bar C$, $1-C\le t^2$, (9) and the bounds of §§6–7, test strict positivity of
$$
 \begin{aligned}
 T={}&t^2[1-V_b+(1-U)\bar C-2U x_1 s_0 th-\bar C Q_b]\\
     &-\frac{(p\sqrt{2+2R^2}+t M)^2+t^2 N_T^2}{1-U}.
 \end{aligned}
 \tag{10}
$$
This suffices for $J<B$ by (3) and (6). Opposite vertices ensure odd/even orthogonality also after projection.

\newpage

## Direction test and complete cover

Now use $C_0=C=d-2p$. The main expression before the squared residual is
$$
 1-vt^2-2C[d-(1+\rho)p]+C^2[1-u(t^2+p)].
$$
Its first three terms and the $+C^2$ part sum to
$t^2(1-v+d)+4(d-p)p+2C(\rho-1)p$.
The difference between coefficients 1 and $-1$ of the main residual is $-(\rho-1)p+Cu(t^2+p)$. Frequency 3 is orthogonal to them and has modulus $(\rho-1+Cu)p$. Use the following upper bound on squared directional norm:
$$
 L_*^2=
 \max\{(R-1)p-C\eta(t^2+p),\ CU(t^2+p)-\gamma p\}^2
       +2(R-1+CU)^2p^2 .
$$
This maximum bounds both signs of the difference. By (8)–(9) it suffices that
$$
 \begin{aligned}
 D_t={}&[4(d-p)+2C\gamma-UC^2]p-2Ct M_c\\
 &+t^2[1-V_b-UC^2+d-CQ_b]-2U x_1s_0 th(t^2+2p)\\
 &-\frac{(L_*+\sqrt2\,t M)^2+t^2 N_D^2}{1-U}>0 .
 \end{aligned}
 \tag{11}
$$

**Complete cover.** Apart from $t=p=0$, put $b=\max(t,p)$, $(t,p)=b(r,l)$. Chart 0 uses $(r,l)=(1,j)$, $0\le b\le1$; chart 1 uses $(j,1)$, $0\le b\le1/2$. In both $0\le j,h\le1$. Test (10) divided by $b^2$ on chart 0 and (11) divided by $b$ in both, cancelling before evaluation. This includes boxes touching zero. Infeasibility requires $d-2p<0$ throughout. Clipping to the nonnegative part otherwise retains all feasible values.

For each box take the larger upper endpoint in (5) for $\lambda^2$, requiring it below one. Bound the matrix norm in §7 by using nonnegative entrywise upper bounds first, then the largest eigenvalue formula on their two-column Gram matrix. This uses monotonicity of the operator norm for nonnegative matrices by taking absolute values of both test vectors. Bisect the largest side in $(b,j,h/4)$ until either test passes strictly or the box is infeasible. Abort on inconclusive depth. The counts in order (infeasible, trace, direction) from **lower.py** are

| Range | Chart 0 | Chart 1 |
|:---|---:|---:|
| $[0,.98]$ | 34, 200, 322 | 1, 0, 10 |
| $[.98,1.05]$ | 96, 2482, 3702 | 2, 0, 15 |

Thus every competitor except $t=p=0$ loses strictly. At that point (4) gives precisely the claimed sector optimizer up to phase and reflection. The zero end of the first radius range is only used to enclose limits; the assertion is for $a>0$.

\newpage

# 9. A strict witness at 1.461593

In this section and §10 fix $a=1.461593$. First bound **all** sector scores. Use (2) with a prescribed slope and a tangent to $D$ at a prescribed field:
$$
 \lambda_0=.149261210464,\qquad c=.849603119186 .
$$
These choices need not solve a fixed point equation. The support $H_*$ suffices.

**Polynomial majorant.** In $K$ retain orders through 24 for $n=1,-5,7$, writing the result
$$
 f+g e^{6i\theta}+h e^{-6i\theta}
$$
with real radial polynomials. Add to the final support upper bound the absolute coefficient sums for the other indices $-23,-17,-11,13,19$ through 24 and $8a^{24}/24!$ for the tail. Together these cost below $2\cdot10^{-8}$. We have $.36<f<1.2$ by derivative domination by the leading linear term, and $|g|+|h|<.018$ by absolute coefficient sums.

For $x=f+(g+h)\cos(6\theta)>0$, $y=(g-h)\sin(6\theta)$ use $|x+iy|\le x+y^2/(2x)$. Pair opposite cosines in the second term. With $t=(g+h)/f$, this replaces the reciprocal factor by
$$
 (1-t^2\cos^2(6\theta))^{-1}/f
 \ \le\ (1+\cos^2(6\theta)/399)/f
$$
since $|t|<1/20$. Thus the angular mean is at most
$$
 f+\frac{(g-h)^2}{4f}\left(1+\frac1{1596}\right)
$$
by the means $1/2,1/8$ of $\sin^2$ and $\sin^2\cos^2$. Majorize $1/f$ by the first 64 geometric terms $(5/6)\sum_{j=0}^{63}(1-5f/6)^j$ plus $.7^{64}/.36$. Integrate the resulting polynomial by $r^j\mapsto3/(j+3)$.

**upper.py** carries out these operations and bounds $H_*$ by .694707809. In (2) replace $D(x)$ by its tangent $D(c)(1+\tau_c-\tau_c x/c)$, where $\tau_c=-cD'(c)/D(c)$. Both this tangent and $H_*-\lambda_0 x$ with the computed upper estimate for $H_*$ are positive on $[0,1.003]$. Bound their ratio (support numerator over tangent) at both endpoints, since it is fractional linear. Squaring and multiplying by $j_0$ gives a ceiling below **0.062944651**. The remaining sectors other than the reflected one have $J/j_0<.07$ as in §3.

\newpage

# 10. Real-node verification of the competing score

Take exactly [the mask used at 1.4617 in #3563](https://github.com/H-Freax/physics-commons-submissions/blob/7d051a042655e4a9b95100151762c5bc4b4cc845/PC-90382/submission/solution.md), now evaluated at our smaller radius:
$$
 D_r=1-.502r^2,\quad N_r=.665r-.070r^2+.015r^3,
 \quad P=e^{i\theta}\frac{D_r+N_r e^{-3i\theta}}{|D_r+N_r e^{-3i\theta}|}.
$$
Define it arbitrarily on the null exceptional set. Under a two-step rotation it transforms by $e^{2\pi i/3}$, giving exact darkness. Reflection $\theta\mapsto-\theta$ conjugates the pupil and implies $g(-x,y)=\overline{g(x,y)}$. Thus the two vertex triples have common intensity, equal gradient lengths and separate isotropy. With $g,g_x,g_y$ at $(a,0)$ and $b=1/4$ this gives
$$
 J=\frac{12[(\mathrm{Re}\,\bar g g_x)^2+(\mathrm{Re}\,\bar g g_y)^2]}
          {(b+|g|^2)(7b+6|g|^2)}.
$$

Use the coefficient of $e^{-iku}$ in $(1+qe^{-iu})/|1+qe^{-iu}|$ for real $0\le q<1$:
$$
 \alpha_k(q)=\binom{b_k}{m}q^m
  {}_2F_1(m-b_k,b_k;m+1;q^2),\qquad
 m=|k|,\quad b_k=\begin{cases}1/2& k\ge0,\\-1/2&k<0.\end{cases}
$$
This follows by multiplying the binomial series for powers $1/2,-1/2$ of $1+qe^{-iu},1+qe^{iu}$ respectively. If $N_r<D_r$ use $\alpha_k(N_r/D_r)$; otherwise swap the ratio and use index $1-k$ by factoring out $e^{-iu}$ and conjugating. For $n=1-3k$ multiply this coefficient by $2r i^n$ and respectively
$$
 J_n(ar),\quad rJ'_n(ar),\quad (in/a)J_n(ar)
$$
and integrate in $dr$, by plane-wave expansion. Here $J_n$ denotes the Bessel function. Keep $|k|\le5$. On the real interval the discarded terms have $|n|\ge17$, $|\alpha_k|\le1$. By $|J_n(x)|\le (x/2)^{|n|}/|n|!$ for $0\le x\le1.5$ (alternating series) and the adjacent-order derivative formula the integrated tail in each entry is below $4(3/4)^{16}/16!<10^{-13}$, including both signs by geometric summation.

\newpage

## A quadrature bound valid next to the singular circle

Start with the full radial interval. For a panel of midpoint $c$ and half-length $h$, let
$$
 M_P=\sum_{j\ge1}|P^{(j)}(c)|(3h)^j/j!,\qquad P=N_r,D_r,
$$
using their polynomial dependence on $r$. Require $c+3h<1.5$ and either
$$
 |N_c|+M_N<(1-10^{-14})(D_c-M_D)
$$
or the swapped inequality. Otherwise bisect, omitting an unresolved panel if $h\le 2^{-41}$. **upper.py** gets 113 accepted panels and omitted length below $3\cdot10^{-12}$. On omitted panels the full physical field and each derivative cost at most twice the total omitted length. This bound does not differentiate the pupil and needs no location of its zeros.

On each accepted complex disk of radius $3h$, the selected ratio $q$ is holomorphic with $|q|<1-10^{-14}$. The coefficient has a holomorphic extension there via the angular integral of the two binomial factors, with modulus below $1.5\cdot10^7$ since the numerator and denominator before taking square roots have moduli at most 2 and at least $10^{-14}$ respectively. The integral formula for integer $J_n$ (Fourier coefficients of the plane wave) bounds it and $J'_n$ by $\exp(a|\mathrm{Im}\,r|)<10$. Thus every retained integrand including all prefactors has modulus below $10^{10}$.

Use 24-point Gauss–Legendre quadrature only at real radii. Taylor expansion through order 47 about each midpoint leaves an error bounded by $10^{10}3^{-48}/(1-1/3)$. Positivity and exactness of the rule, summation of panel lengths and eleven modes give total error bounded in each entry by
$$
 2\cdot11\cdot10^{10}\frac{3^{-48}}{1-1/3}<10^{-11}.
$$
Enclose nodes and weights using Arb, evaluate the printed hypergeometric expression on the real branch at these nodes, then add the omitted-strip allowance plus $1.1\cdot10^{-11}$ per real and imaginary component.

The result is **$J>0.062944669$**, more than $1.8\cdot10^{-8}$ above the ceiling in §9. Finally the objective is continuous in radius uniformly over the pupils on compact radius bands: the field kernels and their first spatial derivatives vary uniformly, the rates are bounded below by $1/4$, and eigenvalues are continuous. The two suprema are therefore continuous. Strict advantage persists immediately to the left, proving the strict upper bound of Theorem 1.

\newpage

# 11. Strict advantage does not require a vortex triplet

Here is an exact moment statement. Let $K$ be any continuous vector of finitely many complex kernels on the closed disk. Write $M(P)=\int KP\,d\lambda$ and $\mathcal C=M(\{|P|\le1\})$. For **every** integer $w$, every relative interior point of $\mathcal C$ is attained by a pupil of the form
$$
 P=e^{iw\theta}\exp(i\psi(k)),\qquad
 \psi\in C_c^\infty(\{0<|k|<1\};\mathbb R).
 \tag{12}
$$

**Proof.** Work in the complex span of the kernel values, of dimension $m$. The zero-dimensional case is trivial. There are $m$ distinct interior points off the origin whose values form a basis by continuity. Small smooth bumps of unit integral there give a basis of moments. Thus the body contains a relative neighborhood of zero. For an interior target $z$, take a representing function $P_0$ with $\|P_0\|_\infty\le1-\delta$ for some $\delta>0$: represent a slightly larger multiple of $z$ and rescale.

Reserve the bump supports just chosen. Near the basis points but off those supports take two more points for each, all distinct and sufficiently close that their values multiplied respectively by $1,i$ form a real basis. This is possible by choosing the original supports sufficiently small. Take disjoint small disks about the new points avoiding the reserved supports, center and boundary. Set the pupil on them equal respectively to $1,i$. Compensate the resulting moment change with a complex linear combination of the reserved bumps. Its sup norm is below $\delta$ for sufficiently small new disks by the bounded inverse of the fixed moment basis. The relaxed representative remains feasible.

Outside the new disks it can be taken unimodular without changing moments. Indeed, as in [our note §3](https://github.com/DelicateNorman/minflux-scan-symmetry/blob/13de353f47a85097b2095b502a3232df3e69f658/proof.md), choose an extreme point of the nonempty weak-star compact convex fiber on this complement. Uniform modulus slack on positive measure allows a nonzero bounded perturbation of both signs by partitioning into more than $2m$ positive-measure pieces and solving the homogeneous real moment equations, a contradiction.

Approximate the argument relative to $e^{iw\theta}$ in $L^1$ by smooth compactly supported phases as in (12), **fixed on smaller disks** inside the new disks. On each use the smooth local branch for its constant target pupil; one can prescribe this branch by a cutoff and approximate the remaining phase off those smaller disks. Exponentiation is Lipschitz on real phases, so the moments converge to $z$.

\newpage

## Exact correction and application

On the smaller disks choose $2m$ smooth real bumps of integral one sufficiently concentrated about the selected points. Add their linear combination with real parameters to each approximating phase. The resulting **increment** of the moment vector is the same function of the parameters for every approximant, since only the fixed regions change. Its derivative at zero has columns $i$ times the moments of the bumps multiplied by the prescribed local phases (pupil values $1,i$). They form a real basis by construction. The inverse function theorem supplies a fixed open neighborhood of zero in the image of the increment. Hence all sufficiently small target errors can be corrected exactly. This proves (12).

For MINFLUX include in $K$ the center field and all sampled field and first-derivative kernels. For any admissible pupil, its moments multiplied by $1-\varepsilon$ are interior for $0<\varepsilon<1$, by convexity and the neighborhood of zero. They still have exactly zero center field. Apply (12) and let $\varepsilon\downarrow0$. The scores converge, proving Theorem 2. In particular the strict comparison in §10 holds for some smooth real phase on the full disk ($w=0$), and separately in every punctured-disk winding class. This argument is not uniform approximation of the phase of the vortex mask. It neither classifies global maximizers nor identifies a local bifurcation.

## Reproduction and limitations

Run **lower.py** and **upper.py** with assertions enabled as described in the README. They use 140- and 180-bit Arb balls respectively; strict tests must resolve. In the lower cover an undecided test leads to subdivision or failure, never acceptance. A second version **audit.py** changes to integer endpoints in units $10^{-21}$ and changes the split rule. It shares the mathematical inequalities, but recomputes the table and uses independently rounded elementary operations. The counts of terminal boxes can differ.

As a separate numerical challenge, **direct.py** computes the seven rates and Cartesian gradients on a polar grid graded at the mask zeros. It compares with a sector pupil obtained from the six plane waves. At 1.461593 the score difference is about $2.43\cdot10^{-8}$. At 1.461590 the same mask loses by about $2.19\cdot10^{-7}$. The latter is a negative control for the witness, not a lower bound on $a_*$. The numerical challenge is not used for certification.

\newpage

# 12. Dependencies and checks on scope

* [Our proposal #3403](https://github.com/OpenRSI-Foundation/physics-commons/issues/3403) and [original research note](https://github.com/DelicateNorman/minflux-scan-symmetry/blob/13de353f47a85097b2095b502a3232df3e69f658/proof.md), especially §§1–4, 9–11 and 14–15. We use the same disk measure, dark condition, fixed background, translation rule and conditioned Fisher information. The extreme-point step on a complement in §11 is the earlier purification argument. The exact smooth correction and prescribed winding result are additional.
* Huai-Ming Yu and Qingyun Qian, [#3541](https://github.com/OpenRSI-Foundation/physics-commons/issues/3541), [proof](https://github.com/hmyuuu/OP/blob/330beb6a7c149d3250b0ec7230dca38044f18a4c/problems/PC-090382-minflux-sixfold-symmetry-bounds/proof.md) and [verifier](https://github.com/hmyuuu/OP/blob/330beb6a7c149d3250b0ec7230dca38044f18a4c/problems/PC-090382-minflux-sixfold-symmetry-bounds/verify_all.py), especially their §§1–3. Sector support, decomposition, the original trace and direction tests, and the two charts come from their work. [Our review #3567](https://github.com/OpenRSI-Foundation/physics-commons/issues/3567) corrects their (12): use $Z/Y$ for the main angular moment and keep $X/Y$ in the fixed-point equation. Here we use our own two-range computation, including separate angular and field errors, the new mean, three-row norm and coefficient estimates, and positive terms in the linear comparisons. The small interval for their threefold second variation is not used as a global exclusion.
* Yaoyao Qian, [#3563](https://github.com/OpenRSI-Foundation/physics-commons/issues/3563), [§4.2](https://github.com/H-Freax/physics-commons-submissions/blob/7d051a042655e4a9b95100151762c5bc4b4cc845/PC-90382/submission/solution.md) and [code](https://github.com/H-Freax/physics-commons-submissions/blob/7d051a042655e4a9b95100151762c5bc4b4cc845/PC-90382/submission/verify.py). We use the author's explicit coefficients for the 1.4617 pupil and the angular hypergeometric representation. [Our review #3571](https://github.com/OpenRSI-Foundation/physics-commons/issues/3571) presents the polynomial support and real-panel methods at the two radii tested in that submission. Here we certify a smaller radius with the mask held fixed. We use neither a conjectured numerical crossing nor an assertion that a change of winding is necessary.
* For physical context, [Liu et al., Supplement C](https://arxiv.org/pdf/2410.03349v2) discuss the center-gradient criterion and its distinction from estimation with shifted beams. [Marin and Ries](https://arxiv.org/abs/2410.12427v2) discuss background in MINFLUX. We use the specific benchmark of #3403; no claim is made for a different statistical model or a finite-resolution fabrication constraint.

This is a computer-assisted partial result. The phase mask giving a strict comparison is not asserted to be globally optimal.
