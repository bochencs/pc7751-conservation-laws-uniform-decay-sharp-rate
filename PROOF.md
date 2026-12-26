# Uniform decay of bounded vanishing-viscosity solutions for two genuinely nonlinear conservation laws

## 1. Statement and approach

Let $K$ be a compact state region which is a rectangle in smooth Riemann coordinates, as in [Talamini, Section 2](https://arxiv.org/pdf/2507.18427). Suppose $f$ is smooth, $A=Df$ is strictly hyperbolic, and both characteristic fields are uniformly genuinely nonlinear on $K$. Suppose the system admits a uniformly convex $C^2$ entropy $E$ with flux $Q$. We use uniform convexity in the sense of the global supporting inequality in [Talamini, (4.12)](https://arxiv.org/pdf/2507.18427). For some $c>0$ and every $v,m\in K$,
$$
 E(v)-E(m)-DE(m)(v-m)\ge c|v-m|^2.
$$
This distinction matters if $K$ is nonconvex in conserved variables. A positive lower Hessian bound on such a set alone need not yield the global inequality. Let
$$
 u_t+f(u)_x=0,\qquad
 u^\epsilon_t+f(u^\epsilon)_x=\epsilon u^\epsilon_{xx}. \tag{1}
$$
Use the vanishing-viscosity definition of that paper. Thus $u$ is a local $L^1$ limit in positive space-time of solutions $u^\epsilon$ of the second equation with values in $K$, along a sequence $\epsilon\downarrow0$. Use the representative continuous in time into local $L^1$.

**Theorem.** If $u(0,\cdot)-d\in L^1(\mathbb R)$ for some $d\in K$, then
$$
 \lim_{t\to\infty}\|u(t,\cdot)-d\|_{L^\infty(\mathbb R)}=0 . \tag{2}
$$
In fact $\|u(t)-d\|_\infty\le C\sqrt{\|u(0)-d\|_1/t}$ for every $t>0$, with $C$ depending only on the system, entropy and state rectangle. No smallness of the range, variation or integral of the data is imposed. This is the assertion in [PC-7751](https://openrsi.foundation/openrsi-physics/commons/p/PC-007751/).

[Talamini, Theorems 1.1 and 1.3](https://doi.org/10.1007/s00526-026-03333-1) give the time continuity and the bound
$$
 \int_0^\infty\int_{\mathbb R}|u-d|^4\,dx\,dt<\infty . \tag{3}
$$
Small space-time averages alone permit narrow peaks. We control them before taking the viscosity limit. First we establish a local estimate for positive waves at small amplitude, without any variation bound at the initial time. We use the small-BV analysis of [Bianchini and Bressan](https://arxiv.org/pdf/math/0111321), abbreviated BB. The normalization of their viscous wave strengths by Riemann coordinates is important. It cancels the leading quadratic source at crossings. We give the other estimates needed to obtain a cubic error. The result applies to curved wave families. For viscous Oleinik bounds on a class of Temple systems see [Haspot and Jana](https://arxiv.org/pdf/2611.34833).

For arbitrary amplitudes consider a shrinking interval of dependence and the largest common length on which spatial oscillations are small. On steps proportional to this length, low dissipation implies that the length at least doubles. This uses the isentropic Liouville theorem of [Ancona, Marconi and Talamini](https://arxiv.org/pdf/2502.12840) and the small-amplitude estimate. The remaining steps consume a bounded total time by a maximal function estimate. One thus finds a slice with uniformly small oscillation on long intervals. Equation (3) locates its values near $d$. Small-amplitude stability and localization then give (2). Section 9 obtains the rate by combining a spatial integral bound with the estimate on positive waves.

## 2. Parabolic bounds and the small-amplitude estimate to be proved

Use a fixed smooth extension of the flux with bounded derivatives outside a neighborhood of $K$. All local constructions near a state $m\in K$ use uniform constants, by a finite covering and the strict inequalities. We allow a slightly larger compact neighborhood for such centers. Local Riemann coordinates are denoted by $R_1,R_2$, with $R_i(m)=0$. Normalize the right eigenvectors $r_i$ to length one, choosing their signs and those of $R_i$ so that
$$
 D\lambda_i r_i>0,\quad h_i:=DR_i r_i>0,\qquad DR_i r_j=0\quad(j\ne i).
$$
The inequalities are uniform. All local Euclidean norms can be changed by uniformly bounded invertible linear maps. In the application of BB one first uses coordinates making $A(m)$ diagonal and then uses the Euclidean length there.

We record two elementary parabolic observations. In variables scaled by $\epsilon$ in both space and time, the viscosity coefficient is one. Bounded solutions in a fixed state set have bounded first and second spatial derivatives in these variables one unit of time after the initial boundary. Indeed use the heat kernel and the term $-A(u)u_x$ on a short fixed interval. The bound for the first derivative times the square root of elapsed time follows by absorption using $\|G_x(t)\|_1\le C/\sqrt t$. Differentiate once and repeat on a shorter interior interval for the second derivative, with the extra term $DA(u)[u_x]u_x$ now bounded. The same estimates follow by starting at a positive time and using parabolic smoothing. Bounded measurable initial functions can be treated by the mild solution for a smooth Lipschitz flux, obtained by contraction in the divergence form of the heat integral.

If two solutions agree initially on a neighborhood of radius $l$ of an interval $J$, then for elapsed time $s>0$
$$
 \|u^\epsilon(s)-v^\epsilon(s)\|_{L^\infty(J)}
 \le C \|u^\epsilon(0)-v^\epsilon(0)\|_\infty
             \exp\big((C_*s-l)/\epsilon\big). \tag{4}
$$
Indeed in unit viscosity use the supremum norm weighted by $\exp(-\operatorname{dist}(x,J))$. Translating the weight by $y$ costs at most $e^{|y|}$. The heat kernels in the difference equation have weighted integrals bounded by $C e^{Cs}$ for $G$ and $C(1+s^{-1/2})e^{Cs}$ for $G_x$. Multiply the integral estimate by $e^{-C_*s}$ and take a running supremum, absorbing the convolution for large $C_*$. Rescale. If the two solutions are already one unit of scaled time inside their existence intervals, the first spatial derivative difference in scaled variables enjoys the square root of this small error on intervals shortened by one scaled unit, by interpolation.

Here is the principal small-amplitude fact.

**Lemma 1.** For small $a>0$, let a solution of the viscous equation in (1) start with $\|v(0)-m\|_\infty\le a$. It stays globally near $m$ and satisfies
$$
 \|v(t)-m\|_\infty\le C a^{2/3} . \tag{5}
$$
There are positive smooth functions $b_i$ bounded above and below and a fixed constant $M$ such that for $D=a^{3/5}$, every interval $J$ of length at most $Dt$ and every $t>0$,
$$
 \int_J \big(\partial_x R_i(v(t,x))-M b_i(v(t,x))/t\big)_+\,dx
       \le C D^2 . \tag{6}
$$
The constants are independent of $m,a,\epsilon$. In particular the error $C a^{6/5}$ in (6) is of higher order than the initial amplitude. The estimates apply to solutions for the extended flux, which consequently stay in the original local chart.

We prove the lemma in Sections 3–6 with viscosity one. Scaling then gives (5)–(6) as written. We need only (5) with an exponent greater than $3/5$.


## 3. Viscous waves on a small-BV comparison solution

### 3.1. Estimates used from BB

Write $U$ for a solution with viscosity one, initial variation at most $d_0\ll1$ and far left state $m$. We will restart these solutions on finite intervals, with constant exterior data. The symbol $d_0$ is an upper bound, so the estimates apply even when the actual variation is much smaller. All BB references use [the preprint numbering](https://arxiv.org/pdf/math/0111321).

By BB Theorem 1 and Sections 2, 5 and 10, $U$ stays within $C d_0$ of $m$ and has variation at most $C d_0$. After a waiting time $s_0=C d_0^{-2}$ there is a decomposition
$$
 \begin{aligned}
 U_x&=\sum_i v_i e_i,\qquad U_t=\sum_i (w_i-\lambda_i^* v_i)e_i,\\
 \lambda_i^*&=\lambda_i(m),\qquad
 e_i=\widetilde r_i(U,v_i,\sigma_i),\qquad
 \sigma_i=\lambda_i^*-\theta(w_i/v_i),\qquad
 L_i=\langle e_i,A(U)e_i\rangle .
 \end{aligned} \tag{7}
$$
Here $\theta$ is the fixed speed cutoff of BB (5.5). The unit vectors in (7) are the smooth center manifold vectors of BB Section 4. At $v_i=0$ they equal $r_i(U)$ for every allowed $\sigma_i$. The difference and its $U$ and $\sigma$ derivatives are $O(|v_i|)$. The composite maps giving $e_i,L_i$ are locally Lipschitz since the differentiated cutoff is supported where $|w_i|\le C|v_i|$. The products in the actual decomposition have the stronger regularity in BB Lemma 5.2.

We use the following quantitative consequences, writing $C$ for constants independent of $d_0$ and of the terminal time. For $s\ge s_0$,
$$
 \begin{aligned}
 &\|v_i\|_1+\|w_i\|_1\le C d_0,\qquad
 \|v_i\|_\infty+\|w_i\|_\infty+\|v_{i,x}\|_1+\|w_{i,x}\|_1
          +\|U_{xx}\|_1\le C d_0^2,\\
 &\|v_{i,x}\|_\infty+\|w_{i,x}\|_\infty\le C d_0^3,\qquad
 |v_{i,x}-(L_i-\lambda_i^*)v_i-w_i|\le C d_0\sum_{j\ne i}|v_j| .
 \end{aligned} \tag{8}
$$
These are BB Proposition 2.1, Lemma 5.4 and (6.16), using a fixed multiple of $d_0$ for the a priori variation bound. In particular
$$
 \|w_i\|_1\le C d_0^2,\quad
 \|L_i-\lambda_i^*\|_\infty\le C d_0,\quad \|\partial_x L_i\|_\infty\le C d_0^2 . \tag{9}
$$
The first bound in (9) follows by integrating the last estimate in (8).

By BB (6.1) and (10.5) we have
$$
 \partial_t v_i+\partial_x(L_i v_i)-v_{i,xx}=\phi_i,\qquad
 \partial_t w_i+\partial_x(L_i w_i)-w_{i,xx}=\psi_i,\qquad
 \iint (|\phi_i|+|\psi_i|)\le C d_0^2 . \tag{10}
$$
All double integrals in this section are over the line and the time interval from $s_0$ to any finite terminal time, unless shortened explicitly. The same-family terms in BB Lemma 6.1 have integrals bounded by $C d_0^3$. More explicitly, for $\theta_i=\theta(w_i/v_i)$ the sum
$$
 \sum_i\left[
  (|v_{i,x}|+|w_{i,x}|)|w_i-\theta_i v_i|
  +|v_{i,x}w_i-v_i w_{i,x}|
  +v_i^2 |\partial_x(w_i/v_i)|^2
             \mathbf 1_{\{|w_i/v_i|<3\delta_1\}}\right] \tag{11}
$$
has this bound, with the cutoff constant $\delta_1$ of that lemma and the last term set to zero where both inputs vanish. See BB (8.2) and Remark 10.1 for the improved versions of (8.1) and (9.1). These estimates use the uniform small-variation hypothesis on $U$ only.

Two details clarify the cubic order in that remark. The area integral BB (8.4) gives $A_i\le\|v_i\|_1\|w_i\|_1=O(d_0^3)$ by (8)–(9), directly supplying the bound needed in BB (8.15). In BB (9.12) keep the factor $O(d_0)$ on the transverse terms in the first line. With the quadratic bound BB (7.3) their integrals are cubic.

### 3.2. Gaining a power in differentiated crossings

For $i\ne j$, the strict gap between the drifts gives
$$
 \iint |v_i v_j|\le C d_0^2,\qquad
 \iint\big(|w_i v_j|+|w_i w_j|\big)\le C d_0^3 . \tag{12}
$$
This is BB Lemma 7.1 applied with (8)–(10). The bounds persist if the two factors are translated independently in space and time, integrating on the common time interval. Indeed the drifts still have separated ranges, and the starting $L^1$ bounds hold at any later time.

We claim that after another $d_0^{-2}$ units of time,
$$
 \iint \big(|v_{i,x}|+|w_{i,x}|\big)(|v_j|+|w_j|)\le C d_0^3,\qquad i\ne j . \tag{13}
$$
This refinement of BB Lemma 7.3 uses a longer heat-kernel interval and a temporal cutoff to remove the starting contribution. Move just the coordinate system to speed $\lambda_i^*$. For either $z=v_i$ or $z=w_i$ and $z'=v_j$ or $w_j$, let $g=\chi z$, where $\chi$ increases from zero at $s_0$ to one at $s_0+d_0^{-2}$, with $|\chi'|\le C d_0^2$. Extend $g$ by zero before $s_0$. Its equation has the form
$$
 g_t-g_{xx}=-B g_x-B_x g+\chi F+\chi' z,\quad
 B=L_i-\lambda_i^*,\quad F=\phi_i\ \text{or}\ \psi_i .
$$
Let $I$ be the supremum over all displacements $(\tau,\xi)$ of the integral of $|g_x(t,x) z'(t+\tau,x+\xi)|$ over the common time domain, with $z'$ also extended by zero outside the time interval. It is finite for a finite horizon by (8). In the heat formula for $g_x$ use the interval $[t-R,t]$, with $R=c d_0^{-2}$ and $c>0$ small and fixed. The term from $g(t-R)$ costs at most $C d_0^2/\sqrt R$ by (12). In the source integral the term with $B g_x$ costs at most $C\sqrt R\,d_0 I$. The terms with $B_x g$ and $\chi' z$ cost at most $C\sqrt R\,d_0^4$ by (9), (12). The same bound for $\chi F$ follows by the supremum bound on $z'$ and (10). In detail one fixes the heat time and spatial translation in the convolution before applying these space-time bounds, and then integrates $|G_x|$. Thus
$$
 I\le C d_0^2 R^{-1/2}+ C\sqrt R(d_0 I+d_0^4) .
$$
Choosing $c$ small proves (13). In what follows the estimates integrating differentiated crossings start at $s_1=s_0+d_0^{-2}$.


## 4. Cubic errors after changing the normalization

The following calculation identifies which quadratic terms in BB's estimates actually occur. All space-time error bounds in this section start at $s_1$. Write $O_1(d_0^3)$ for a term with space-time integral of its absolute value at most $C d_0^3$. The constant is uniform in the terminal time.

### 4.1. The leading crossing term

We claim
$$
 \sum_i r_i\phi_i
   =\sum_{i\ne j}(\lambda_j-\lambda_i)v_i v_j\,Dr_i r_j+O_1(d_0^3), \tag{14}
$$
with unstarred eigenvectors and eigenvalues evaluated at $U$. Here is a derivation from the first equation of the gradient decomposition, equivalent to collecting terms in BB (A.10).

For each $i$ let $P_i(U,v_i,w_i)=v_i e_i$, $\omega_i=w_i-\lambda_i^* v_i$ and $J_i=\omega_i e_i$. Use subscripts $v,w$ on $P_i$ for composite derivatives, while on $e_i=\widetilde r_i(U,v_i,\sigma_i)$ use partial derivatives in the three independent arguments $U,v,\sigma$. The center manifold identity BB (A.3) is
$$
 A e_i=L_i e_i+v_i e_{i,U} e_i+(L_i-\sigma_i)v_i e_{i,v}.
$$
Put $a_i=v_{i,x}-L_i v_i$, $c_i=w_{i,x}-L_i w_i$. Since $v_i P_{i,v}+w_i P_{i,w}=P_i+v_i^2 e_{i,v}$, we have
$$
 U_{xx}-A U_x=
 \sum_i\big(P_{i,v}a_i+P_{i,w}c_i+\sigma_i v_i^2 e_{i,v}\big)
           +\sum_{i\ne j} P_{i,U}P_j .
$$
Differentiate this in $x$ and compare with the time derivative of $\sum_i P_i$. By (10),
$$
 \begin{aligned}
 \sum_i(P_{i,v}\phi_i+P_{i,w}\psi_i)
   ={}&\sum_i\big[
       a_i\partial_xP_{i,v}+c_i\partial_xP_{i,w}
       +\partial_x(\sigma_i v_i^2 e_{i,v})-P_{i,U}\textstyle\sum_j J_j\big]\\
     &+\sum_{i\ne j}\partial_x(P_{i,U}P_j).
 \end{aligned} \tag{15}
$$
The left side differs from $\sum r_i\phi_i$ by $O_1(d_0^3)$ since $P_{i,v}=r_i+O(|v_i|)$ and $P_{i,w}=O(|v_i|)$. On the right the last sum has the same cubic bound by (8), (12), (13), since $P_{i,U}=v_i e_{i,U}$ and $|\partial_x e_{i,U}|\le C(|U_x|+|v_{i,x}|+|w_{i,x}|)$.

For each summand use $U_x=\sum P_j$ and first take contributions of $P_j,J_j$ with $j\ne i$. The terms of order two are exactly those from
$$
 a_i P_{i,vU}P_j-P_{i,U}J_j .
$$
Indeed $P_{i,vU}=Dr_i+O(|v_i|)$, $P_{i,wU}=O(|v_i|)$, and the derivative of the term with $\sigma_i v_i^2$ through $U$ has a factor $v_i^2$. Replace $a_i$ by $-\lambda_i v_i$ and $J_j$ by $-\lambda_j v_j r_j$ in this display. Every error is bounded in integral by $C d_0^3$ by (8)–(9), (12)–(13). This gives the sum on the right of (14).

It remains to bound the contributions obtained by using only $U_x=P_i$ and $U_t=J_i$ in the $i$-th summand. Temporarily drop $i$, set $r=w/v$, and denote by $\partial_x^\circ$ the differentiation with this substitution for $U_x$, retaining the actual $v_x,w_x$. We have
$$
 P_v=e+v e_v+r\theta' e_\sigma,\qquad P_w=-\theta'e_\sigma,\qquad c-r a=v r_x .
$$
After cancellation of the terms $a\theta' r_x e_\sigma$, the contribution in question is
$$
 v(a-\omega)e_U e+
  [2v_x(a+\sigma v)-\theta' r_x v^2]e_v+
  v(a+\sigma v)\partial_x^\circ e_v
      -v r_x\partial_x^\circ(\theta'e_\sigma). \tag{16}
$$
We verify the bound explicitly. Let $b=\sum_{j\ne i}|v_j|$, $H=|w-\theta v|$, and let $\mathcal C$ denote $|r|\le 3\delta_1$. Equations (8) and (7) give
$$
 \begin{gathered}
 |a-\omega|\le C d_0 b,\quad |a+\sigma v|\le C d_0 b+H,\quad
 |v_x|\le C(|v|+d_0 b)\ \text{on }\mathcal C,\\
 |v|\le C(|v_x|+d_0 b)\ \text{where }H>0,\qquad
 |v r_x|\mathbf 1_{\mathcal C}\le C(|w_x|+|v_x|).
 \end{gathered}
$$
For the second line use that $|w|>\delta_1 |v|$ wherever $H>0$, with $d_0$ small relative to $\delta_1$. In particular $|v|H$ and $|v_x|H$ have cubic integrals by (11)–(12). The first two terms of (16) now have cubic integrals by (11)–(13) and $v^2 r_x=v w_x-wv_x$.

For the third term use
$$
 |\partial_x^\circ e_v|\le C(|v|+|v_x|+|r_x|\mathbf 1_{\mathcal C}).
$$
The first two parts follow from the bounds just given. In the last part $H\le C|v|$ on $\mathcal C$, so use (11) for $v^2|r_x|$ and (13) for $b|v r_x|\mathbf 1_{\mathcal C}$. Finally
$$
 |\partial_x^\circ(\theta'e_\sigma)|
 \le C\mathbf 1_{\mathcal C}\big(|v|^2+|v_x|+|v||r_x|\big).
$$
Here $e_\sigma,e_{\sigma U},e_{\sigma\sigma}=O(|v|)$. Use the bound for $|v_x|$ on $\mathcal C$, (11) for $v^2|r_x|$ and $v^2 r_x^2\mathbf 1_{\mathcal C}$, and (13) for the remaining differentiated crossing. This proves (14). The ratio formulas are applied where $v\ne0$. Near $v=0,w\ne0$ the cutoff and its derivatives vanish. On the simultaneous zero set the first derivatives of $v,w$ vanish almost everywhere, and the product identities hold by the Lipschitz chain rule. This is also the convention in the BB estimates.

### 4.2. Riemann normalization

Set
$$
 p_i=h_i(U)v_i,\qquad \alpha_i=L_i+\partial_x\log h_i(U).
$$
The correction in the drift is necessary. It gives the current identity $\alpha_i p_i-p_{i,x}=h_i(L_i v_i-v_{i,x})$. Therefore
$$
 \begin{aligned}
 \partial_t p_i+\partial_x(\alpha_i p_i)-p_{i,xx}
   &=h_i\phi_i+Dh_i[U_t v_i+U_x(L_i v_i-v_{i,x})]\\
   &=h_i\phi_i+\sum_{j\ne i}(\lambda_i-\lambda_j)v_i v_j Dh_i r_j
       +O_1(d_0^3).
 \end{aligned} \tag{17}
$$
For the $j=i$ part of the bracket use $|v_i(\omega_i-a_i)|\le C d_0 |v_i|\sum_{j\ne i}|v_j|$. For $j\ne i$ use (12)–(13) directly as in (15). For a fixed $i$ multiply (14) by $DR_i$ and combine the two orders of each pair. The quadratic terms in (17) cancel because
$$
 Dh_i r_j=D^2 R_i[r_j,r_i]+DR_i Dr_i r_j
          =DR_i(Dr_i r_j-Dr_j r_i),\qquad j\ne i .
$$
The second equality differentiates $DR_i r_j=0$. Thus the entire right side of (17) is $O_1(d_0^3)$.

We also have, at each time $s\ge s_1$,
$$
 \begin{aligned}
 \|p_i-\partial_x R_i(U)\|_1&\le C d_0^3,\\
 \|\alpha_i-\lambda_i(U)\|_\infty&\le C d_0^2,\qquad
 \|\partial_x(\alpha_i-\lambda_i(U))\|_1\le C d_0^2 .
 \end{aligned} \tag{18}
$$
Indeed the first pointwise error is $O(\sum |v_j|^2)$, and the drift error has the form $O(|v_i|+|U_x|)$. Its derivative is bounded by $C(|v_{i,x}|+|w_{i,x}|+|v_i||U_x|+|U_{xx}|+|U_x|^2)$ using (7). This proves (18) by (8).


## 5. An estimate for positive gradients

### 5.1. A moving threshold on each comparison solution

For $j\ne i$ solve the scalar equation
$$
 (\lambda_i-\lambda_j)Db_i r_j+b_i D\lambda_i r_j=0 \tag{19}
$$
locally with $b_i=1$ on the $i$-curve through $m$. The gap permits integration along the $j$-curves, with smooth positive $b_i$ and uniform bounds. There is just one transverse family.

In the small-BV estimates above let $s$ denote absolute time, even if the comparison solution was initialized later than time zero. Use them only after the stated waiting time from that initialization. For $M$ large put $P_i^*=M b_i(U)/s$ and $Z_i=(p_i-P_i^*)_+$. Write $\mathcal L_i g=\partial_s g+\partial_x(\alpha_i g)-g_{xx}$. Equation (1) with viscosity one and (18) give
$$
 \mathcal L_i P_i^*
   =\frac{M}{s}\, b_i D\lambda_i r_i\,v_i-\frac{M b_i}{s^2}
       +\frac{M}{s} e_i^*,\qquad \|e_i^*(s)\|_1\le C d_0^2 . \tag{20}
$$
Indeed the derivative of $b_i$ along the equation contributes $Db_i(\alpha_i-A)U_x-D^2b_i[U_x,U_x]$. Add $b_i\partial_x\alpha_i$. Replace $\alpha_i$ by $\lambda_i$ and $U_x$ by $\sum_j v_j r_j$, at the indicated cost by (8), (18). The $j$-coefficient vanishes by (19).

On the positive set of $Z_i$, the first term in (20) is at least $c M p_i/s$ for a fixed $c>0$. Since $p_i=Z_i+M b_i/s$ there, the second term is covered when $cM\ge1$. The scalar Kato inequality applied to (17) yields
$$
 \mathcal L_i Z_i\le -\frac{cM}{s} Z_i+F_i+\frac{M}{s}|e_i^*|,
 \qquad F_i\ge0,\qquad \iint F_i\le C d_0^3 . \tag{21}
$$
One can use convex smooth approximations of the positive part. The transport correction involves $\partial_x\alpha_i$ times the defect of positive homogeneity and tends to zero locally, while the parabolic correction has the favorable sign. This proves the inequality in distributions.

### 5.2. Restarting on short intervals

Return to the solution $v$ of Lemma 1 with viscosity one, with arbitrary initial variation. First suppose that up to the time under consideration it stays within $A_0=K_0 a^{2/3}$ of $m$, where $K_0$ is a fixed large constant. Thus $A_0/D\to0$ as $a\downarrow0$. Define
$$
 Z_i^v(s,x)=\big(\partial_x R_i(v)-M b_i(v)/s\big)_+ .
$$
Fix a smooth $0\le k\le1$ equal to one on $[-1,1]$ and zero outside $[-2,2]$. Put
$$
 Y(s)=\sup_{i,y}\int k\left(\frac{x-y}{Ds}\right) Z_i^v(s,x)\,dx . \tag{22}
$$
This is continuous for $s>0$ by parabolic regularity, uniformly in translations on compact positive time intervals. We will show $Y(s)\le N D^2$ for a fixed $N$.

For any fixed $T_0$, uniformly on $0<t\le T_0 D^{-3}$ one has, for small enough $a$,
$$
 \|v(t)-m\|_\infty+\sqrt t\,\|v_x(t)\|_\infty\le C a . \tag{23}
$$
Use the diagonalized convected heat kernels of $A(m)$ and the remaining term $-(A(v)-A(m))v_x$. If the running supremum of the left hand side is $B$, the convolution and its derivative cost at most $C B^2\sqrt t$ in this norm, since $\int_0^t(s(t-s))^{-1/2}ds=\pi$. Thus continuation gives (23) because $a\sqrt{T_0 D^{-3}}=\sqrt{T_0}\,a^{1/10}$. For bounded initial functions the same initial bound follows by the short-time heat estimate, or the contraction for this weighted norm. In particular $Y=0$ on this time interval.

Suppose $t\ge T_0D^{-3}$ and $Y(s)\le N D^2$ for $s\le t$. We estimate (22) at $t$ for a fixed $i,y$. Use the times
$$
 s_0'=(1-2D)t,\qquad s_1'=(1-D)t .
$$
At time $s_0'$ retain the actual solution on $[y-B_0 D t,y+B_0 D t]$ and extend it by $m$ on both sides. Here $B_0$ is a fixed constant larger than $10+2 C_*+2\max_i|\lambda_i^*|$, with $C_*$ from (4). The resulting data have variation at most
$$
 C_{B_0}\big(M D+N D^2+A_0\big)\le C_{B_0,M}D=:d_0 . \tag{24}
$$
Indeed cover by a bounded number of intervals of length $D s_0'$. On any such interval the positive variation of each $R_i$ is at most $CM D+ND^2$ by (22). The absolute variation is at most twice the positive variation plus the absolute endpoint difference, bounded by $C A_0$. Add the two extension jumps. Use $ND\le1$ and $A_0\le D$, so the final coefficient is independent of $N,K_0$.

Start a new small-BV solution $U$ from these data. Choose $T_0$ sufficiently large so $D t$ exceeds the full waiting time $s_1$ of Sections 3–4, since $d_0$ is the fixed multiple of $D$ in (24). On $s_1'\le s\le t$ all the estimates hold, including the cubic integrals. By (4), on the support of
$$
 k_s(x)=k\left(\frac{x-y-\lambda_i^*(s-t)}{Ds}\right)
$$
the solution $U$ and its first derivative differ from $v,v_x$ by at most $C e^{-c' D t}$, using also the interpolation following (4). This bound holds on a slightly larger interval as well. Both solutions are within the uniform parabolic bounds there. By (18),
$$
 \int_{\operatorname{supp} k_s}|Z_i-Z_i^v|(s,x)\,dx
       \le C_{B_0,M}D^3 . \tag{25}
$$
The same estimate holds over the full interval of radius $2Ds$ about the moving center. Indeed $Dt\,e^{-c' Dt}=o(D^3)$ for the times considered here. Also $|\alpha_i-\lambda_i^*|\le C A_0+C_{B_0,M}D^2+Ce^{-c'Dt}\le D$ there for small $a$.

Test (21) by $k_s$. The bound
$$
 |\partial_s k_s+\alpha_i\partial_x k_s+\partial_{xx} k_s|
       \le C/s
$$
has a constant independent of $M,N,K_0$. This follows from the drift bound, the support of $k$ and $D^2 s\ge1$. The integral of $Z_i^v$ over that support is at most $C Y(s)$ by covering it by translates of the inner region of the cutoff. Thus for $I(s)=\int k_s Z_i$,
$$
 I'(s)\le -\frac{cM}{s} I(s)+\frac C s Y(s)+\frac{C_{B_0,M} D^2}{s}
                    +\int F_i(s,x)\,dx .
$$
Use the integrating factor $s^{cM}$ from $s_1'$ to $t$. The integral of the third term without that factor on this interval is $O_{B_0,M}(D^3)$ since the interval length is $Dt$. Use (25) at both ends and take the supremum over centers and families. This gives
$$
 Y(t)\le \left[(1-D)^{cM}+
       \frac{C}{cM}\big(1-(1-D)^{cM}\big)\right]N D^2+C_{B_0,M}D^3 . \tag{26}
$$
First fix $M$ large so that $C/(cM)<1/2$. The bracket is then at most $1-c_1D$ with fixed $c_1>0$ for small $D$. Fix $N>2 C_{B_0,M}/c_1$. Choose $a$ small after these choices and $K_0$. Formula (26) precludes a first time with $Y=ND^2$. This proves (6) under the running amplitude assumption, with constants independent of $K_0$.


## 6. Closing the small-amplitude argument

In a small ball about $m$ the relative entropy
$$
 H_m(v)=E(v)-E(m)-DE(m)(v-m)
$$
is uniformly comparable to $|v-m|^2$ and its relative flux $G_m=Q(v)-Q(m)-DE(m)(f(v)-f(m))$ satisfies $|G_m|\le C H_m$. If a center is at the boundary of the prescribed state set we can instead use a local uniformly convex entropy defined in a full ball. For completeness, its construction in the two local Riemann coordinates uses the equations $\partial_i Q=\lambda_i\partial_i E$. Their compatibility is a linear equation $\partial_{12}E=A_1\partial_1 E+A_2\partial_2 E$ with smooth coefficients. Prescribe the squares of the respective coordinates on the two axes. Integrating the equations for $\partial_1 E$ and $\partial_2 E$ in the opposite coordinates is a contraction on a small rectangle and gives compatible smooth derivatives. The gradient at the center is zero and the Hessian there is positive definite. All these local estimates are uniform over the compact set of centers.

For the small-range solution and viscosity one, $H_m$ satisfies $\partial_s H_m+\partial_x G_m\le\partial_{xx}H_m$. At any $t\ge1$, integration from zero to $t$ against $\exp(-\sqrt{1+((x-y)/t)^2})$ gives
$$
 \int_{y-t}^{y+t}|v(t,x)-m|^2\,dx\le C a^2 t . \tag{27}
$$
Indeed the logarithmic derivative in $x$ is bounded by $1/t$ and the absolute second derivative is bounded by twice the weight divided by $t^2$. Gronwall over time $t$ thus costs a fixed constant. The initial term is bounded by $C a^2 t$. The weighted inequality also follows by truncating the weight and passing to the limit.

On each side of $y$ take an interval adjacent to $y$ of length $a^{2/3}t\le Dt$. By (27) each contains a point with distance to $m$ at most $C a^{2/3}$. Compare each $R_i(v(t,y))$ to the value at the point on the left for its upper bound and the point on the right for its lower bound. By (6) the cost is at most $C(a^{2/3}+D^2)$. Consequently $\|v(t)-m\|_\infty\le C' a^{2/3}$, with $C'$ independent of $K_0$ in the running assumption. For $t<1$ use (23). Fix $K_0>2 C'$ and reduce the initial threshold once more. This closes the amplitude assumption by continuity. The bounded solution exists for all times by parabolic continuation. This proves Lemma 1.

We will use also the following consequence in any viscosity. If the initial data of Lemma 1 agree with $m$ outside a bounded interval, then
$$
 \int_{\mathbb R}|v(s,x)-m|^2\,dx\le C\int_{\mathbb R}|v(0,x)-m|^2\,dx . \tag{28}
$$
Use the same entropy inequality with weights of increasing length and let that length tend to infinity for fixed $s$. By (5) the whole solution stays within the range of the local uniformly convex entropy.


## 7. Growth of the spatial scale at low dissipation

For an interval $J$ write $\operatorname{osc}_J v=\sup_{x,y\in J}|v(x)-v(y)|$. This section concerns smooth viscous solutions with range in the entire prescribed $K$. Choose a fixed $0<q<1/10$ so small that $C_*q<1/16$ in (4).

**Lemma 2.** Fix any sufficiently small $a>0$ and any finite $B>0$. There are $\Lambda>4$ and $\eta>0$ with the following property. Let $V$ solve the viscous equation with coefficient $0<\nu\le B$ in $(-\Lambda,\Lambda)\times\mathbb R$ with values in $K$. Suppose
$$
 \int_{-\Lambda}^{\Lambda}\int_{-\Lambda}^{\Lambda}\nu|V_x|^2\,dx\,ds<\eta . \tag{29}
$$
For $z\in[-2,2]$ suppose the oscillation of $V(0)$ on each of $[-1/4,1/4]$ and $[z-1/4,z+1/4]$ is at most $a$. Then
$$
 |V(q,0)-V(q,z)|\le a/2 . \tag{30}
$$

**Proof.** Otherwise take a sequence with expanding squares, dissipation tending to zero on them and violation of (30), with $z_n\to z$ after extraction. Write $V_n$ for these solutions and suppose $\nu_n\to\nu_\infty$. If $\nu_\infty>0$, interior parabolic compactness gives local uniform convergence on a subsequence. The limit is constant in space by (29) and then constant in time by the equation, which gives a contradiction.

If $\nu_n\to0$, the solutions converge on a subsequence strongly in local space-time $L^1$ to a constant $m\in K$. Here are the details of this use of compensated compactness. For every smooth entropy pair $(H,G)$ on the state rectangle, the production is
$$
 \partial_s H(V_n)+\partial_x G(V_n)
   =\partial_x\big(\nu_n DH(V_n)V_{n,x}\big)
     -\nu_n D^2H(V_n)[V_{n,x},V_{n,x}] . \tag{31}
$$
The first term tends to zero in local $H^{-1}$, and the second tends to zero in local measure norm. This gives compactness in local $H^{-1}$ by the usual interpolation argument. In dimension two measures embed locally into $W^{-1,p}$ for $1<p<2$, and the left side is bounded in $W^{-1,r}$ for $r>2$ on bounded sets. The div-curl lemma gives the entropy commutation identities for the Young measure. We use the two-field reduction for genuinely nonlinear systems on a Riemann rectangle, exactly as in the proof of [Ancona–Marconi–Talamini, Theorem 5.2, at (5.21)](https://arxiv.org/pdf/2502.12840). It yields a point mass almost everywhere, hence the strong local compactness. Equation (31) now gives zero production for every $C^2$ entropy of the limit on the whole plane. Theorem 1.4 of the same paper makes the limit constant.

At time zero the traces converge weakly to $m$ and their entropy values converge weakly to $E(m)$. In fact for a smooth compactly supported spatial test, the time increment of its pairing with $H(V_n)$ is bounded on a fixed compact time interval by $C|s'-s|+o(1)$. Integrate (31), moving both derivatives of $\nu_n\partial_{xx}H(V_n)$ to the test. The dissipation term is $o(1)$ by (29). This applies to the two linear entropies and to $E$, and space-time convergence identifies the values at time zero. The weak convergence holds against bounded-interval indicators, also for the intervals translated by $z_n$, by boundedness and $z_n\to z$.

On either initial interval the mean therefore tends to $m$, so every value there is within $a+o(1)$ of $m$ by the oscillation assumption. The entropy is uniformly convex locally near $m$. Consequently integrating $E(V_n)-E(m)-DE(m)(V_n-m)$ over either interval shows
$$
 \int_J |V_n(0,x)-m|^2\,dx=o(1) \tag{32}
$$
on both of them. This local quadratic lower bound at nearby states follows by Taylor expansion, also at a boundary state using a smooth local extension. No comparison between distant states in a possibly nonconvex state rectangle is needed.

For each of the two centers $y=0,z_n$ extend the corresponding data by $m$ outside its interval. Let $v_n$ be the resulting solution with viscosity $\nu_n$. Lemma 1 applies with initial bound $2a$. By (28), $\int |v_n(q)-m|^2=o(1)$. For each fixed $0<l<(2a)^{3/5}q$ choose a point on each side of $y$ within distance $l$ where $|v_n(q)-m|=o(1)$. The comparison by positive derivatives used after (27), now using (6), gives
$$
 \limsup_n |v_n(q,y)-m|\le C\big(l/q+(2a)^{6/5}\big).
$$
Let $l\downarrow0$. By (4) the difference from $V_n(q,y)$ tends to zero since $C_*q<1/16$. The two centers now differ by at most $2 C(2a)^{6/5}$ in the limsup, strictly less than $a/2$ for sufficiently small $a$. This proves the lemma.

We emphasize the two uses of smallness. The available oscillation bound at the initial time is only on intervals of unit length or less in the rescaled variables. The low dissipation on a much larger square gives a common limiting mean at the two centers, without requiring the intervening or later states to be in the same small ball.


## 8. From the fourth-power bound to uniform decay

Suppose (2) fails. For some $b>0$ there are times tending to infinity with essential supremum distance from $d$ greater than $b$. For each such time a finite spatial interval of length one already witnesses distance greater than $b$ on a set of positive measure. By local time continuity the distance exceeds $3b/4$ on a set of positive space-time measure in the following unit time interval and the same spatial interval. Strong local convergence permits choosing a diagonal sequence of approximants $U_n=u^{\epsilon_n}$ with points $(T_n,X_n)$ in those boxes such that
$$
 T_n\to\infty,\qquad \epsilon_n\downarrow0,\qquad
 |U_n(T_n,X_n)-d|> b/2 . \tag{33}
$$
We may also require, for any fixed large $C_0$ chosen below,
$$
 \int_{T_n/16}^{2T_n}\int_{|x-X_n|\le C_0 T_n}|U_n-d|^4\,dx\,dt\le C_2 \tag{34}
$$
with $C_2$ independent of $n$. Indeed before choosing the point, enclose all possible boxes in (34) by one larger compact rectangle for that index. The original solution satisfies (3), and the approximants are uniformly bounded. This needs no uniform convergence on expanding windows along the initial sequence.

Fix $a>0$ small enough for Lemmas 1 and 2 and so small that the bound in (5) starting with $2a$ is less than $b/4$. Take a fixed speed $V_0$ with $V_0 q\ge1$ and $V_0>C_*+1$. We use, suppressing $n$ on $T,X,\epsilon$, the intervals
$$
 I(s)=[X-T-V_0(T-s),\,X+T+V_0(T-s)] .
$$
Choose $C_0>V_0+10$. Define the measure on the time line
$$
 d\mu(s)=\mathbf1_{[T/8,\,3T/4]}(s)
          \left(\int_{|x-X|\le (V_0+5)T}\epsilon |U_{n,x}|^2(s,x)\,dx\right)ds .
$$
We have
$$
 \mu(\mathbb R)\le C_3 \tag{35}
$$
independently of $n$. To see this, use (31) for the entropy relative to $d$ and a nonnegative smooth cutoff equal to one on the indicated box, supported in the larger rectangle of (34), with derivatives of orders one and two bounded by $C/T$ and $C/T^2$. Use the lower bound on $D^2 E$ for the dissipation. The absolute values of the relative entropy and flux on $K$ are at most $C|U_n-d|^2$ by Taylor expansion near $d$ and boundedness elsewhere. The integral of this square in (34) is at most $C T$ by Cauchy–Schwarz. This proves (35).

### 8.1. A time with a macroscopic spatial scale

The parabolic bound in Section 2 gives $|U_{n,x}|\le C/\epsilon$ on the middle half of the time interval. Therefore each interval of length $c a\epsilon$ there has oscillation at most $a$. Apply Lemma 2 with $B=1/(c a)$ and fix its $\Lambda,\eta$. Choose $0<\gamma<1/(32\Lambda)$ and set $r_*=\gamma T$. For $s\in[T/4,\,3T/5]$ let
$$
 r(s)=\max\{r\le r_*:\ 
   |U_n(s,x)-U_n(s,y)|\le a
      \ \text{whenever }x,y\in I(s),\ |x-y|\le r\}. \tag{36}
$$
Continuity gives the maximum, and $r(s)\ge c a\epsilon$ for all large $n$.

Start at $s=T/4$. Stop if $r(s)=r_*$. Otherwise, while $s<T/2$, take a step of length $q r(s)$, writing $r=r(s)$. Every endpoint lies in the domain of (36). Call a step good if
$$
 \mu([s-\Lambda r,s+\Lambda r])<\eta r . \tag{37}
$$
On each good step,
$$
 r(s+q r)\ge\min(2r,r_*) . \tag{38}
$$
Indeed take any $x,y\in I(s+qr)$ with $|y-x|\le2r$. The intervals of radius $r/4$ about them lie in $I(s)$ since $V_0 q\ge1$. Rescale around $(s,x)$ by $r$ in both variables. The viscosity is $\epsilon/r\le B$. The square in (29) lies in the box used in (35), and its rescaled dissipation is at most $r^{-1}\mu([s-\Lambda r,s+\Lambda r])$. Both oscillation hypotheses of Lemma 2 hold by (36), with $z=(y-x)/r$. This gives (38).

The total length of the bad steps is bounded independently of $T$. Every point of such a step belongs to an interval of length $2\Lambda r$ carrying mass at least $\eta r$. The uncentered Hardy–Littlewood maximal inequality for $\mu$ and (35) bound the measure of their union by $C\Lambda C_3/\eta$. The successive steps have disjoint interiors.

Suppose the process reaches $T/2$ or passes it without ever attaining $r_*$, including at the last endpoint. This takes finitely many steps for fixed $n$ by the lower bound on $r(s)$. Each consecutive group of good steps immediately before a bad one has total duration at most the duration of that bad step by (38) and geometric summation. The terminal group of good steps has duration at most $q r_*$. It follows that
$$
 T/4\le 2C\Lambda C_3/\eta+q\gamma T ,
$$
which is impossible for large $T$. Thus there is a time $s_n\in[T/4,3T/5]$ with $r(s_n)=\gamma T$. No lower regularity in time for the scale in (36) was needed.

### 8.2. Identifying the state and propagating to the observation point

At this time
$$
 \sup_{x\in I(s_n)} |U_n(s_n,x)-d|\le a+o(1) . \tag{39}
$$
To verify the uniformity of the error, rescale by $T_n$ in space and time about spatial center $X_n$. Estimate (34) gives convergence to $d$ in fourth power on the resulting fixed box, with integral at most $C_2/T_n^2$. Pair the rescaled equation with any fixed smooth nonnegative spatial weight of integral one supported inside an interval of length $\gamma$. Such pairings have uniformly bounded time derivatives, by boundedness of $f,U_n$ and of the rescaled viscosity $\epsilon_n/T_n$. The same bounds hold for all translations of that weight inside the box. The pairings therefore converge to $d$ uniformly in the translations and in time on $[1/4,3/5]$. Indeed an error bounded below at any such time would persist on a time interval of fixed length and contradict the fourth-power convergence by Hölder. Each point of the rescaled interval $I(s_n)$ lies in a subinterval of length $\gamma$ contained in it. Compare its value with the appropriate translated average using (36). This proves (39).

Finally, retain $U_n(s_n)$ on $I(s_n)$ and extend by $d$ outside. By (39) the new data have distance at most $2a$ from $d$. Lemma 1 keeps the corresponding viscous solution within $b/4$ of $d$ for all later times. At $(T_n,X_n)$ the difference from the original approximant is at most
$$
 C\exp\!\left(\frac{(C_*-V_0)(T_n-s_n)-T_n}{\epsilon_n}\right)
$$
by (4). This tends to zero, contradicting (33). The proof of (2) is complete.


## 9. The square-root rate

In fact under precisely the same hypotheses there is a constant depending only on the fixed system, entropy and state rectangle such that, with $M_0=\|u(0)-d\|_1$,
$$
 \|u(t)-d\|_\infty\le C\sqrt{M_0/t},\qquad t>0 . \tag{40}
$$

### 9.1. A spatial integral bound for the limit

We first record
$$
 \|u(t)-d\|_1\le C M_0 . \tag{41}
$$
Here is a derivation using the cuttable entropies from [Ancona–Marconi–Talamini, Section 3.1](https://arxiv.org/pdf/2502.12840). The argument below uses (3), whose proof uses the global supporting inequality in Section 1. No further application of that inequality to distant states is needed in this step.

Write $\mu_E=-\partial_t E(u)-\partial_x Q(u)\ge0$. This nonnegative measure on positive space-time has mass at most $C M_0$. Subtract the affine pair at $d$ and integrate against cutoffs equal to one on $[0,R]\times[-R,R]$, supported in $[0,2R]\times[-2R,2R]$, with derivatives of size $C/R$. The initial term is at most $C M_0$ by time continuity. The other terms are bounded by
$$
 \frac C R\iint_{\text{cutoff transition}} |u-d|^2
       \le C\left(\iint_{\text{cutoff transition}} |u-d|^4\right)^{1/2}\longrightarrow0
$$
by (3). Use an additional increasing cutoff at time zero and pass to the trace if necessary.

We construct a Lipschitz entropy pair $(H,G)$ with $H\asymp |u-d|$, $|G|\le C H$ and production bounded above by $C\mu_E$. Use either Riemann coordinate $w$ on the full rectangle, denoting the other by $z$. The smooth Goursat entropy and flux kernels $(\Theta[\xi],\Xi[\xi])$ of the cited Section 3.1 with constant datum one satisfy
$$
 \Theta[\xi](\xi,z)>0,\qquad
 \Xi[\xi](\xi,z)=\lambda_i(\xi,z)\Theta[\xi](\xi,z).
$$
They and their derivatives are bounded on the compact parameter set, and $\Theta[\xi]\ge c>0$ when $|w-\xi|\le r_0$ for a common $r_0>0$. For $\sigma=1,-1$ put $l=\sigma(w-w(d))$. Take the pair
$$
 \int_0^{l_+} e^{P s}\,\beta(s/\delta)\,
       (\Theta,\Xi)[w(d)+\sigma s](w,z)\,ds , \tag{42}
$$
where $\beta$ is smooth nondecreasing, zero near zero and one on $[1,\infty)$. The endpoint relation above makes (42) an entropy pair by differentiation. The Hessian of its entropy in state coordinates is bounded below by $-C_P\,\mathrm{Id}$ uniformly in $\delta>0$. Indeed only the derivative of $\beta(l/\delta)$ introduces a potentially unbounded term, a nonnegative multiple of $Dl\otimes Dl$ since the endpoint value of $\Theta$ is positive. Adding a fixed multiple of $E$ therefore gives nonnegative Hessian. By the viscous identity and passage to the limit for each fixed $\delta$, (42) has production bounded above by $C_P\mu_E$.

Let $\delta\downarrow0$. The resulting entropy is at least $c' l_+$ for sufficiently large fixed $P$. To see this, the fraction of the integral of $e^{Ps}$ on $[0,l]$ lying in $s\le l-r_0$ is at most $e^{-P r_0}$, whereas the kernel is uniformly positive on the rest. The absolute values of entropy and flux are bounded by $C_P l_+$. Summing both signs and both coordinates gives the asserted pair, since the coordinate map and its inverse are smooth on the compact rectangle. Integrate its production inequality on an interval shrinking inward with speed greater than the bound for $|G|/H$. The lateral terms are nonpositive by the linear cutoff argument, giving $\int_{-R}^R H(u(t))\le C M_0+C\mu_E(\mathbb R_+\times\mathbb R)$. Time continuity and $R\uparrow\infty$ prove (41).

### 9.2. Iteration at large times

We may assume $M_0=1$ by considering $u(M_0 t,M_0 x)$, which merely changes the viscosity sequence to $\epsilon/M_0$. The case $M_0=0$ follows already from (3). In this normalization (3) has a uniform constant by Talamini's Theorem 1.3.

For a given approximating sequence put
$$
 A(s)=\sup_{R<\infty}\ \limsup_{\epsilon\to0}
       \|u^\epsilon(s)-d\|_{L^\infty([-R,R])}.
$$
For every fixed $\rho>0$ there is a **uniform** $T_\rho$ such that $A(s)\le\rho$ for $s\ge T_\rho$. Indeed if this failed for a sequence of normalized problems, one could select $T_n\to\infty$, a finite interval for each index, and approximants with distance greater than $\rho$ at a point of that interval at $T_n$. Choose the approximants far enough along the respective sequences to obtain (34) with a uniform constant, using the larger box enclosing all choices of center in that interval. The rest of Section 8 applies verbatim with the common constants and contradicts this selection. This observation uses local convergence for each problem separately.

Pass to a subsequence along which $u^\epsilon(t)\to u(t)$ in local $L^1$ at almost every time, and define $A$ on this subsequence. At any such time $t\ge 2T_\rho$, we claim
$$
 A(t)\le C A(t/2)^{6/5}+C t^{-1/2} . \tag{43}
$$
Here $\rho$ is sufficiently small. Fix any finite observation interval. Enlarge it by $2\sqrt t+1+C_* t$ on each side. At $t/2$ keep the viscous data there and extend by $d$ outside. For any $a>A(t/2)$ below the threshold of Lemma 1, these data have distance at most $a$ from $d$ for all sufficiently small viscosities of this subsequence. At time $t$ the restarted solution and the original approximant differ by $o(1)$ uniformly on the observation interval enlarged by $\sqrt t$, by (4).

For the restarted solution, (6) implies an upper bound on every increasing increment of each Riemann coordinate over lengths at most $\sqrt t$, given by
$$
 C\big(t^{-1/2}+a^{6/5}\big).
$$
Indeed subdivide the segment into at most $1+2\sqrt t/(D t)$ intervals of length at most $Dt/2$, with $D=a^{3/5}$. Their total threshold contribution is at most $C/\sqrt t$, and the sum of excesses is bounded by $C D^2+C D/\sqrt t$. By (41) and the local slice convergence, the integral of the distance to $d$ for the restarted solution over the enlarged observation interval at $t$ is at most $C+o(1)$. For any point in the observation interval, find a point on each side within distance $\sqrt t$ with distance to $d$ at most $(C+o(1))/\sqrt t$. Use the two one-sided comparisons of Section 6. This bounds the limsup on the observation interval as in (43) with $a$ in place of $A(t/2)$. Let $a\downarrow A(t/2)$ and take the supremum over the intervals.

Choose $\rho$ such that $C\rho^{1/5}\le1/4$ in (43), and take $T_\rho\ge1$. For almost every $t$, (43) applies at every dyadic predecessor above $2T_\rho$. Iterating down to $[T_\rho,2T_\rho]$ gives $A(t)\le C' t^{-1/2}$, since $\sqrt2/4<1$ and $T_\rho$ is uniform. Local slice convergence gives the same bound for the limit at almost every such time. Time continuity into local $L^1$ extends it to every positive time, using the fixed range bound at bounded times and increasing the constant there. Scaling back proves (40).


The exponent is sharp even for a diagonal pair of Burgers equations. Take $f(v,w)=(v^2/2,4w+w^2/2)$ on $[-1,1]^2$, $d=0$ and initial values $(a\,\mathbf 1_{[0,1]},0)$ for $0<a\le1$. The second component remains zero. The scalar entropy solution, which is the vanishing-viscosity limit, has a rarefaction from zero and a right shock. The fan reaches the shock at $t=2/a$. Thereafter $v=x/t$ on $0<x<\sqrt{2at}$ and zero elsewhere, by the shock speed and conservation of mass. Hence its supremum is $\sqrt{2a/t}$ for $t\ge 2/a$.

