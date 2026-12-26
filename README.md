# PC-007751: Uniform Spatial Decay and Sharp Square-Root Rate for Bounded Vanishing-Viscosity Solutions of $2 \times 2$ Conservation Laws

This repository contains a complete affirmative resolution (**Answer: Yes**, with the sharp $t^{-1/2}$ rate) of OpenPhysics Commons problem **PC-007751**.

## Main Result

Let $K$ be a compact state region that is a rectangle in smooth Riemann coordinates for a strictly hyperbolic, uniformly genuinely nonlinear $2 \times 2$ system $u_t + f(u)_x = 0$ admitting a uniformly convex $C^2$ entropy $E$ in the global supporting sense of Talamini (`arXiv:2507.18427`, Eq. (4.12)):
$$E(v) - E(m) - DE(m)(v - m) \ge c|v - m|^2 \qquad (\forall v, m \in K).$$
Let $u$ be a bounded global vanishing-viscosity solution (a local $L^1$ limit of $u_t^\epsilon + f(u^\epsilon)_x = \epsilon u_{xx}^\epsilon$ valued in $K$ as $\epsilon \downarrow 0$, taking the representative continuous in time into $L^1_{\mathrm{loc}}(\mathbb{R})$). If $u(0, \cdot) - d \in L^1(\mathbb{R})$ for some $d \in K$, then—with **no** smallness hypothesis on the amplitude, total variation, or $L^1$ norm of the initial data—
$$\lim_{t \to \infty} \|u(t, \cdot) - d\|_{L^\infty(\mathbb{R})} = 0,$$
and in fact
$$\|u(t, \cdot) - d\|_{L^\infty(\mathbb{R})} \le C \sqrt{\frac{\|u(0, \cdot) - d\|_{L^1(\mathbb{R})}}{t}} \qquad (\forall t > 0),$$
where $C$ depends only on the system, entropy, and state rectangle $K$. The $t^{-1/2}$ exponent is sharp (realized by a diagonal pair of Burgers equations).

## Proof Structure

1. **Small-amplitude viscous positive-wave control without initial BV (`PROOF.md` §§2–6, Lemma 1):** Starting from the Bianchini–Bressan (`arXiv:math/0111321`) small-BV viscous wave decomposition, we refine differentiated crossing integrals to $O(d_0^3)$ (§3.2) and renormalize viscous wave strengths by Riemann coordinates $p_i = h_i(U)v_i$, $\alpha_i = L_i + \partial_x \log h_i(U)$ (§4.2) to cancel the leading quadratic crossing source identically, leaving an $O_1(d_0^3)$ error. Applying a moving positive-wave threshold $M b_i(U)/s$ and restarting on adaptive short intervals (§5) yields $\int_J (\partial_x R_i(v) - M b_i(v)/t)_+\,dx \le C a^{6/5}$ on intervals of length $\le a^{3/5}t$ and global amplitude stability $\|v(t) - m\|_\infty \le C a^{2/3}$ without any initial variation bound (§6).
2. **Macroscopic scale doubling at low dissipation (`PROOF.md` §7, Lemma 2):** Combining compensated compactness and the Liouville theorem of Ancona–Marconi–Talamini (`arXiv:2502.12840`, Theorems 1.4 and 5.2) with Lemma 1 proves that low viscous dissipation forces the oscillation scale to double on steps proportional to the current scale.
3. **Uniform $L^\infty$ decay (`PROOF.md` §8):** Using Talamini's $L^4$ space-time bound (`arXiv:2507.18427`, Theorems 1.1 and 1.3; `doi:10.1007/s00526-026-03333-1`) and an uncentered Hardy–Littlewood maximal estimate on bad steps produces a macroscopic-scale slice uniformly close to $d$, ruling out persistent spikes via finite-speed localization (Eq. (4)) and Lemma 1.
4. **Sharp $t^{-1/2}$ rate (`PROOF.md` §9):** Constructing a Lipschitz entropy pair via Goursat kernels (`arXiv:2502.12840`, §3.1) yields $\|u(t) - d\|_1 \le C\|u(0) - d\|_1$, and a dyadic iteration combining this spatial $L^1$ bound with the positive-wave bound (6) establishes $\|u(t) - d\|_\infty \le C\sqrt{\|u(0) - d\|_1 / t}$.

## Repository Contents

- `paper.pdf` / `paper/main.pdf` / `paper.tex` — Complete typeset manuscript and LaTeX source.
- `PROOF.md` — Complete self-contained proof in Markdown.
- `check_7751.py` & `check_output.txt` — Pure standard-library Python exact rational consistency checks (432 profile derivative identities, 432 Riemann-coordinate crossing cancellations, 818 threshold and adaptive-time bounds).
- `AI_TRAJECTORY.md` & `trace/session_trace.jsonl` — Sanitized chronological derivation and independent-review trace (76 events across 2 sessions).
- `CITATION.cff` & `SHA256SUMS` — Citation metadata and SHA-256 checksums.

## Verification

```bash
python3 -I -B check_7751.py
shasum -a 256 -c SHA256SUMS
```
