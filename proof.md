# Rigorous Universal, Uniform-Gas, and Exchange-Only Lieb–Oxford Bounds in Two Dimensions (`PC-4728`)

## 1. Problem Statement, Context, and Main Results

We address Physics Commons problem **`PC-4728`** (*Optimal universal Lieb–Oxford constants in two and three spatial dimensions*). For spatial dimension $d \in \{2, 3\}$ and any normalized antisymmetric $N$-electron state $\Psi$ on $\mathbb{R}^d$ (allowing arbitrary spin polarizations, with spin summed in the one-body density $\rho_\Psi \ge 0$, $\int_{\mathbb{R}^d} \rho_\Psi = N$, $\rho_\Psi \in L^1(\mathbb{R}^d) \cap L^{1+1/d}(\mathbb{R}^d)$), the indirect Coulomb energy for the $1/|x - y|$ interaction is
$$W[\Psi] := \left\langle \Psi,\; \sum_{1 \le j < k \le N} \frac{1}{|x_j - x_k|}\,\Psi \right\rangle - D_d(\rho_\Psi, \rho_\Psi), \qquad D_d(\rho, \rho) := \frac{1}{2}\iint_{\mathbb{R}^d \times \mathbb{R}^d} \frac{\rho(x)\rho(y)}{|x - y|}\,dx\,dy.$$
The universal Lieb–Oxford constant $C_d$ is the smallest constant such that
$$W[\Psi] \ge -C_d \int_{\mathbb{R}^d} \rho_\Psi(x)^{1+1/d}\,dx$$
for all $N \ge 1$ and all such states $\Psi$ (in fact our proof applies equally to arbitrary mixed states and classical $N$-point probability laws with one-body marginal $\rho \in L^1 \cap L^{1+1/d}$).

### Prior State of the Art and Honest Scope

- **Three dimensions ($d = 3$):** The floating bcc Wigner crystal gives $C_3 \ge 1.44423$ (Lewin–Lieb–Seiringer 2019, `arXiv:1905.09138`); rigorous upper bounds progressed through $1.5765$ (Lewin–Lieb–Seiringer 2022, `arXiv:2203.12473`), $1.5342$ (Ye Li, *Phys. Rev. A* 114, 062811, 2026), and $C_3 < C_0 = \frac{9}{10}(4\pi/3)^{1/3} \approx 1.4508$ (Gunnar K. Pálsson, `arXiv:2612.12980`, Dec 2026). For 3D Slater determinants (exchange-only), Ye Li (`arXiv:2612.19596`, Dec 2026) proved $C_{3,\mathrm{x}} \le 1.0935$ against the 1-electron Lane–Emden value $C_{3,1} \approx 1.0918$.
- **Two dimensions ($d = 2$):** The 2D triangular Wigner crystal gives the lower bound $C_2 \ge -c_{\mathrm{WC},2} = 1.9605157893\dots$ (Seidl–Vuckovic–Gori-Giorgi 2016, `arXiv:1508.01715`; Lewin–Lieb–Seiringer 2019, `arXiv:1905.09138`). However, for 31 years the only published rigorous **pure-local** upper bound (explicitly highlighted in the `PC-4728` statement) has been
  $$C_2 \le 192\sqrt{2\pi} \approx 481.275 \qquad \text{(Lieb–Solovej–Yngvason, Phys. Rev. B 51, 10646 (1995), cond-mat/9502024)}.$$
  (Benguria–Gallegos–Tušek, `arXiv:1106.5772`, obtained a *non-local* bound with local constant $(4/3)^{3/2}\sqrt{5\pi-1} \approx 5.90$ plus an unavoidable additive gradient-energy term.)
- **Scope:** This work represents **rigorous partial progress on `PC-4728`**: it improves the 31-year rigorous pure-local 2D upper bound $C_2$ by more than a factor of **225×** (closing $99.963\%$ of the entire gap $[1.960516, 481.275]$) and establishes sharp 2D uniform-gas and 2D exchange-only bounds, all verified in pure Python standard-library exact dyadic-rational interval arithmetic (`python3 -IS verify_all.py`). The exact optimal values of $C_2$ and $C_3$ remain open.

### Summary of Main Theorems

**Theorem 1 (Universal Pure-Local 2D Lieb–Oxford Bound).** *For every $N \ge 1$ and every $N$-particle quantum state (pure or mixed) or symmetric probability law on $(\mathbb{R}^2)^N$ with one-body density $\rho \in L^1(\mathbb{R}^2) \cap L^{3/2}(\mathbb{R}^2)$,*
$$W[\Psi] \ge -C_2^{\mathrm{cert}} \int_{\mathbb{R}^2} \rho(x)^{3/2}\,dx,$$
*where $C_2^{\mathrm{cert}}$ is certified in exact dyadic-rational arithmetic to satisfy **$C_2 \le 2.13838132$** (a $225.06\times$ improvement over $192\sqrt{2\pi} \approx 481.275$, leaving only $9.07\%$ above the 2D triangular Wigner crystal lower bound $1.96051579$).*

**Theorem 2 (Sharp Closed-Form 2D Uniform Electron Gas / Jellium Bounds — Elementary Proof).** *For the indirect Coulomb energy per particle $c_{\mathrm{UEG}}(1, 2)$ of the 2D uniform electron gas (jellium) at unit density (equivalently, any translation-invariant 2D point process with uniform intensity $\rho_0$),*
$$-c_{\mathrm{UEG}}(1, 2) \le 6\sqrt{\frac{6\pi}{175}} \le 1.96916809 \qquad \text{(uniform 3D ball smearing)},$$
*and with parabolic 3D radial smearing $\mu_{2/5}(r) = \frac{75}{76\pi}(1 - \frac{2}{5} r^2)\mathbf{1}_{r \le 1}$,*
$$-c_{\mathrm{UEG}}(1, 2) \le \sqrt{\frac{259\,977\,800\,\pi}{210\,729\,057}} \le 1.96870597.$$
*Both bounds lie strictly below the 2D uniform ion-disk energy $2\sqrt{\pi} - \frac{8}{3\sqrt{\pi}} \approx 2.040402$ and within $0.418\%$ of the 2D triangular Wigner crystal lower bound $1.96051579$.*

**Theorem 3A (Closed-Form Analytic 2D Exchange-Only Bound — Zero Computer Assistance).** *For every 2D one-body density matrix $0 \le \gamma_1 \le 1$ (in particular, every 2D $N$-electron Slater determinant $\Phi$ of arbitrary spin polarization) with spin-summed density $\rho \in L^1(\mathbb{R}^2) \cap L^{3/2}(\mathbb{R}^2)$,*
$$E_{\mathrm{x}}[\gamma_1] := -\frac{1}{2}\iint_{\mathbb{R}^2 \times \mathbb{R}^2} \frac{|\gamma_1(x, y)|^2}{|x - y|}\,dx\,dy \ge -\frac{\sqrt{10\pi}}{3} \int_{\mathbb{R}^2} \rho(x)^{3/2}\,dx, \qquad \frac{\sqrt{10\pi}}{3} \le 1.86833041 < 1.96051579 \le C_2.$$
*In particular, $C_{2,\mathrm{x}} < C_2$ strictly in two dimensions.*

**Theorem 3B (Nearly-Tight Density-Matrix-Weighted 2D Exchange-Only Bound).** *Under the same hypotheses as Theorem 3A (for arbitrary spin polarization),*
$$E_{\mathrm{x}}[\gamma_1] \ge -C_{2,\mathrm{x}}^{\mathrm{cert}} \int_{\mathbb{R}^2} \rho(x)^{3/2}\,dx,$$
*where $C_{2,\mathrm{x}}^{\mathrm{cert}}$ is certified in exact dyadic-rational arithmetic to satisfy **$C_{2,\mathrm{x}} \le 1.70759623$** (within $2.21\%$ of the 2D one-electron Lane–Emden constant $C_{2,1} \approx 1.670719$; for spin-unpolarized densities, spin scaling yields $E_{\mathrm{x}}[\rho] \ge -2^{-1/2} C_{2,\mathrm{x}}^{\mathrm{cert}} \int \rho^{3/2}$).*

---

## 2. Regularity, Isometric $\mathbb{R}^2 \hookrightarrow \mathbb{R}^3$ Embedding, and Exact 3D-Ball Electrostatics

### Lemma 2.1 (Elementary 2D Hartree Finiteness on $L^1 \cap L^{3/2}$)
For every measurable $\rho \ge 0$ with $N = \int_{\mathbb{R}^2} \rho < \infty$ and $I = \int_{\mathbb{R}^2} \rho^{3/2} < \infty$, the Coulomb integrand $\rho(x)\rho(y)|x - y|^{-1}$ is integrable on $\mathbb{R}^2 \times \mathbb{R}^2$ and
$$D_2(\rho, \rho) \le \frac{1}{2} N^2 + \frac{(4\pi)^{2/3}}{2} I^{4/3} < \infty.$$

*Proof.* Split $\mathbb{R}^2 \times \mathbb{R}^2$ into $\{|x - y| \ge 1\}$ and $\{|x - y| < 1\}$. On $\{|x - y| \ge 1\}$, $\rho(x)\rho(y)|x - y|^{-1} \le \rho(x)\rho(y)$, integrating to $\le N^2$. On $\{|x - y| < 1\}$, set $K_1(z) = |z|^{-1}\mathbf{1}_{|z| < 1}$. In polar coordinates, $\|K_1\|_{L^{3/2}(\mathbb{R}^2)}^{3/2} = 2\pi \int_0^1 r^{-3/2} r\,dr = 4\pi$. Since $\frac{2}{3} + \frac{2}{3} = 1 + \frac{1}{3}$, Young's convolution inequality yields $\|\rho * K_1\|_{L^3} \le \|\rho\|_{L^{3/2}}\|K_1\|_{L^{3/2}} = (4\pi)^{2/3} I^{2/3}$. Applying Hölder's inequality with exponents $(3/2, 3)$ gives $\int \rho (\rho * K_1) \le \|\rho\|_{L^{3/2}}\|\rho * K_1\|_{L^3} \le (4\pi)^{2/3} I^{4/3}$. Dividing by $2$ concludes the proof. $\square$

### Lemma 2.2 (Isometric $\mathbb{R}^2 \hookrightarrow \mathbb{R}^3$ Embedding and Unconditional 3D Onsager–Newton Lower Bound)
Embed $\mathbb{R}^2 \hookrightarrow \mathbb{R}^3$ via $\tilde{x} := (x, 0)$ and set $\tilde{\rho}(dx, dz) := \rho(x)\,dx \otimes \delta_0(dz)$. Let $\mu \ge 0$ be any radially symmetric probability measure on $\mathbb{R}^3$ ($\int_{\mathbb{R}^3} \mu = 1$) with finite 3D Coulomb self-energy $D_3(\mu, \mu) := \frac{1}{2}\iint_{\mathbb{R}^3 \times \mathbb{R}^3} |X - Y|^{-1}\,d\mu(X)\,d\mu(Y) < \infty$. For any $\lambda > 0$ and $x \in S := \{x \in \mathbb{R}^2 : 0 < \rho(x) < \infty\}$, define the rescaled 3D radial smearing measure centered at $\tilde{x} = (x, 0)$:
$$\mu_{x,\lambda}(Y) := \lambda^3 \rho(x)^{3/2}\,\mu\!\left(\lambda \rho(x)^{1/2}(Y - \tilde{x})\right), \qquad \eta_\lambda(Y) := \int_S \rho(x)\,\mu_{x,\lambda}(Y)\,dx.$$
Then for every $N$-particle state $\Psi$ with one-body density $\rho \in L^1(\mathbb{R}^2) \cap L^{3/2}(\mathbb{R}^2)$,
$$W[\Psi] \ge -\lambda\,D_3(\mu, \mu)\int_{\mathbb{R}^2} \rho(x)^{3/2}\,dx - \frac{1}{2}\iint_{S \times S} \frac{\rho(x)\rho(y)}{|x - y|}\,\psi_\mu(a_\lambda, b_\lambda)\,dx\,dy, \tag{2.1}$$
where $a_\lambda := \lambda |x - y| \rho(x)^{1/2}$, $b_\lambda := \lambda |x - y| \rho(y)^{1/2}$, and
$$\psi_\mu(a, b) := 1 - 2 D_3(\mu_{0,a}, \mu_{e_1,b}), \qquad \mu_{p,c}(Y) := c^3 \mu\big(c(Y - p)\big). \tag{2.2}$$

*Proof.* Since $\rho \in L^1 \cap L^{3/2}$, the exceptional set $\mathbb{R}^2 \setminus S$ has $\rho$-measure zero, hence probability zero for each particle coordinate $x_j$ under $|\Psi(x_1,\dots,x_N)|^2$ (and $\sum_j D_3(\mu_{x_j,\lambda}, \mu_{x_j,\lambda}) = \lambda D_3(\mu, \mu)\sum_j \rho(x_j)^{1/2}$ has finite expectation $\lambda D_3(\mu, \mu) \int \rho^{3/2} < \infty$).
For any $x \ne y$ in $S$, since $\mu \ge 0$ is radially symmetric in $\mathbb{R}^3$, 3D Newton's theorem yields
$$2 D_3(\mu_{x,\lambda}, \mu_{y,\lambda}) \le \frac{1}{|\tilde{x} - \tilde{y}|} = \frac{1}{|x - y|}. \tag{2.3}$$
By Tonelli's theorem and (2.3), the nonnegative 3D measure $\eta_\lambda$ has finite 3D Coulomb energy:
$$D_3(\eta_\lambda, \eta_\lambda) = \frac{1}{2}\iint_{S \times S} \rho(x)\rho(y)\cdot 2 D_3(\mu_{x,\lambda}, \mu_{y,\lambda})\,dx\,dy \le D_2(\rho, \rho) < \infty.$$
Therefore, for $|\Psi|^2$-a.e. $(x_1, \dots, x_N) \in S^N$, the signed measure $\sigma = \sum_{j=1}^N \mu_{x_j,\lambda} - \eta_\lambda$ has both positive and negative parts of finite 3D Coulomb energy, so 3D electrostatic positivity (Plancherel's theorem in $\mathbb{R}^3$) holds unconditionally:
$$0 \le D_3(\sigma, \sigma) = \sum_{1 \le j < k \le N} 2 D_3(\mu_{x_j,\lambda}, \mu_{x_k,\lambda}) + \sum_{j=1}^N D_3(\mu_{x_j,\lambda}, \mu_{x_j,\lambda}) - 2\sum_{j=1}^N D_3(\mu_{x_j,\lambda}, \eta_\lambda) + D_3(\eta_\lambda, \eta_\lambda).$$
Applying (2.3) to every pair $j < k$, taking the expectation in $\Psi$, and subtracting $D_2(\rho, \rho)$ from both sides gives
$$W[\Psi] \ge -\lambda D_3(\mu, \mu)\int \rho^{3/2} - \Big(D_2(\rho, \rho) - D_3(\eta_\lambda, \eta_\lambda)\Big),$$
because $\langle \Psi, 2\sum_j D_3(\mu_{x_j,\lambda}, \eta_\lambda) \Psi \rangle = 2\int_S \rho(x) D_3(\mu_{x,\lambda}, \eta_\lambda)\,dx = 2 D_3(\eta_\lambda, \eta_\lambda)$. Finally, scaling $Y = \tilde{x} + |x - y| Z$ in $2 D_3(\mu_{x,\lambda}, \mu_{y,\lambda})$ yields $2 D_3(\mu_{x,\lambda}, \mu_{y,\lambda}) = |x - y|^{-1} \cdot 2 D_3(\mu_{0,a_\lambda}, \mu_{e_1,b_\lambda})$, which gives (2.1)–(2.2). $\square$

### Lemma 2.3 (Exact 3D Uniform-Ball Pair Interaction, Global $C^3$ Regularity, and Monotonicity)
Let $\mathrm{ball}_R(p)$ denote the uniform probability measure on the 3D Euclidean ball $B_R(p)$ of radius $R > 0$. For all $r_1, r_2 > 0$, set $M := \max(r_1, r_2)$ and $m := \min(r_1, r_2)$. Then $f(r_1, r_2) := 2 D_3(\mathrm{ball}_{r_1}(0), \mathrm{ball}_{r_2}(e_1))$ equals:
1. **$r_1 + r_2 \le 1$ (disjoint balls):** $f_1(r_1, r_2) = 1$.
2. **$|r_1 - r_2| \ge 1$ ($B_m \subset B_M$):** $f_2(r_1, r_2) = \dfrac{3 M^2 - 1 - \frac{3}{5} m^2}{2 M^3}$.
3. **$|r_1 - r_2| \le 1 \le r_1 + r_2$ (entire partial-overlap regime, for all $r_1, r_2 > 0$):**
   $$f_3(r_1, r_2) = 1 - \frac{(r_1 + r_2 - 1)^4\Big(1 + 4(r_1 + r_2) + 10 r_1 r_2 - 5(r_1 - r_2)^2\Big)}{160\,r_1^3 r_2^3}. \tag{2.4}$$
Moreover:
- *(Global $C^3$ regularity)* $f \in C^3((0, \infty)^2)$ globally across all branch curves.
- *(Monotonicity)* $f(r_1, r_2)$ is monotonically nonincreasing in both $r_1$ and $r_2$. Consequently, for any convex combination $\mu = \sum_{i=1}^K w_i\,\mathrm{ball}_{r_i}$ ($w_i > 0, \sum w_i = 1$), $\psi_\mu(a, b) = 1 - \sum_{i,j} w_i w_j f(r_i/a, r_j/b)$ is globally $C^3((0, \infty)^2)$, monotonically nonincreasing in both $a > 0$ and $b > 0$, and vanishes identically whenever $r_{\max}/a + r_{\max}/b \le 1$.

*Proof.* The electrostatic potential of $\mathrm{ball}_R(0)$ at distance $s = |y|$ is $V_R(s) = \frac{3 R^2 - s^2}{2 R^3}$ for $s \le R$ and $1/s$ for $s \ge R$. Since $\partial_R V_R(s) = \frac{3(s^2 - R^2)}{2 R^4} \mathbf{1}_{s < R} \le 0$ pointwise, averaging over $\mathrm{ball}_r(e_1)$ proves monotonicity in $r_1$, and symmetry gives monotonicity in $r_2$. Cases 1 and 2 follow from Newton's theorem and $\frac{3}{4\pi m^3}\int_{|z|\le m} |e_1 + z|^2\,dz = 1 + \frac{3}{5} m^2$.

For Case 3, fix $r_1, r_2 > 0$ with $|r_1 - r_2| \le 1 \le r_1 + r_2$ and evaluate $f(r_1, r_2) = \frac{3}{4\pi r_1^3}\int_{|x|\le r_1} V_{r_2}(|x - e_1|)\,dx$ in spherical coordinates $s = |x - e_1|$ centered at $e_1$. The surface area of the sphere $\partial B_s(e_1)$ inside $B_{r_1}(0)$ is $4\pi s^2$ for $0 \le s \le (r_1 - 1)_+$, and $\pi s(r_1^2 - (s - 1)^2)$ for $|1 - r_1| \le s \le 1 + r_1$. Because $|r_1 - r_2| \le 1$, we have $(r_1 - 1)_+ \le r_2 \le 1 + r_1$. Set $h(s) := \frac{3 r_2^2 - s^2}{2 r_2^3}\,\pi s(r_1^2 - (s - 1)^2)$. Its even part in $s$ is $\frac{3 r_2^2 - s^2}{2 r_2^3}\cdot 2\pi s^2$, so whenever $r_1 \ge 1$,
$$\int_{1 - r_1}^{r_1 - 1} h(s)\,ds = \int_0^{r_1 - 1} \big(h(s) + h(-s)\big)\,ds = \int_0^{r_1 - 1} \frac{3 r_2^2 - s^2}{2 r_2^3}\,(4\pi s^2)\,ds.$$
Hence for *both* $r_1 \le 1$ and $r_1 \ge 1$, the inner full-sphere term merges identically into the lower integration limit $1 - r_1$:
$$f(r_1, r_2) = \frac{3}{4\pi r_1^3}\left(\int_{1 - r_1}^{r_2} h(s)\,ds + \pi \int_{r_2}^{1 + r_1} \big(r_1^2 - (s - 1)^2\big)\,ds\right).$$
Evaluating the elementary polynomial integrals yields (2.4) identically (with 17 Laurent monomials in $(r_1, r_2)$). Finally, direct polynomial factorization gives
$$f_1 - f_3 = \frac{(r_1 + r_2 - 1)^4\big(1 + 4(r_1 + r_2) + 10 r_1 r_2 - 5(r_1 - r_2)^2\big)}{160\,r_1^3 r_2^3},$$
$$f_2\big|_{r_1 \ge r_2 + 1} - f_3 = -\frac{(r_1 - r_2 - 1)^4\big(5 r_1^2 + 20 r_1 r_2 - 4 r_1 + 5 r_2^2 + 4 r_2 - 1\big)}{160\,r_1^3 r_2^3}$$
(and symmetrically across $r_2 - r_1 = 1$). Because all branch differences vanish to fourth order along every interface and the denominators $2 r_1^3, 2 r_2^3, 160 r_1^3 r_2^3$ never vanish on $(0, \infty)^2$, $f \in C^3((0, \infty)^2)$ globally. $\square$

---

## 3. The 2D Legendre–Exponential Bessel PSD Kernel and Control Reduction

### Lemma 3.1 (Exact Laplace–Bessel Legendre Identity)
For every integer $k \ge 0$ and every $\gamma > 0$,
$$J_k(\gamma) := \int_0^\infty J_0(u)\,u^k e^{-\gamma u}\,du = \frac{k!\,P_k\!\left(\dfrac{\gamma}{\sqrt{1 + \gamma^2}}\right)}{(1 + \gamma^2)^{(k+1)/2}}, \tag{3.1}$$
where $J_0$ is the zeroth Bessel function of the first kind and $P_k$ is the $k$-th Legendre polynomial. In particular, $|J_k(\gamma)| \le k! (1 + \gamma^2)^{-(k+1)/2}$ and $\frac{d}{d\gamma} J_k(\gamma) = -J_{k+1}(\gamma)$.

*Proof.* Using $J_0(u) = \frac{1}{2\pi}\int_0^{2\pi} e^{i u \cos\theta}\,d\theta$ and Fubini's theorem for $\gamma > 0$,
$$J_0(\gamma) = \frac{1}{2\pi}\int_0^{2\pi} \frac{d\theta}{\gamma - i\cos\theta} = \frac{1}{\sqrt{1 + \gamma^2}}.$$
For any $|t| < \gamma$, shift $\gamma \mapsto \gamma - t$:
$$\sum_{k=0}^\infty J_k(\gamma)\,\frac{t^k}{k!} = \int_0^\infty J_0(u)\,e^{-(\gamma - t) u}\,du = \frac{1}{\sqrt{1 + (\gamma - t)^2}} = \frac{1}{\sqrt{1 + \gamma^2}}\,\frac{1}{\sqrt{1 - 2\frac{\gamma}{\sqrt{1+\gamma^2}}\,\frac{t}{\sqrt{1+\gamma^2}} + \left(\frac{t}{\sqrt{1+\gamma^2}}\right)^2}}.$$
Expanding the right-hand side via the generating function $(1 - 2 x w + w^2)^{-1/2} = \sum_{k=0}^\infty P_k(x) w^k$ with $x = \gamma / \sqrt{1 + \gamma^2}$ and $w = t / \sqrt{1 + \gamma^2}$ and matching powers of $t^k$ gives (3.1). Finally, $P_k(\cos\alpha) = \frac{1}{\pi}\int_0^\pi (\cos\alpha + i\sin\alpha\cos\phi)^k\,d\phi$ yields $|P_k(x)| \le 1$ on $[-1, 1]$. $\square$

### Lemma 3.2 (2D Bessel PSD Kernel Positivity and Unconditional $L^{5/4}$ Fubini Justification)
Fix scales $\beta_1, \dots, \beta_S > 0$, positive weights $\lambda_1, \dots, \lambda_R > 0$, and real functions
$$\Phi_\ell(q) = \sum_{s=1}^S e^{-\beta_s q} \sum_{m=1}^{D_s} c_{\ell, s, m}\,q^m \qquad (\ell = 1, \dots, R), \tag{3.2}$$
where every power satisfies $m \ge 1$ (so $\Phi_\ell(0) = 0$ and $\Phi_\ell \in L^2(\mathbb{R}_+)$). Define the symmetric elementary algebraic kernel on $(0, \infty)^2$:
$$\tilde{G}_M(a, b) := \sum_{\ell=1}^R \lambda_\ell \int_0^\infty J_0(u)\,\Phi_\ell(u/a)\,\Phi_\ell(u/b)\,du = \sum_{s_1, s_2 = 1}^S \sum_{m=1}^{D_{s_1}} \sum_{k=1}^{D_{s_2}} M^{(s_1, s_2)}_{m, k}\,\frac{1}{a^m b^k}\,J_{m+k}\!\left(\frac{\beta_{s_1}}{a} + \frac{\beta_{s_2}}{b}\right), \tag{3.3}$$
where $M^{(s_1, s_2)}_{m, k} := \sum_{\ell=1}^R \lambda_\ell\,c_{\ell, s_1, m}\,c_{\ell, s_2, k}$. Then for every $\rho \in L^1(\mathbb{R}^2) \cap L^{3/2}(\mathbb{R}^2)$ and every $\lambda > 0$, with $a_\lambda = \lambda |x - y| \rho(x)^{1/2}$ and $b_\lambda = \lambda |x - y| \rho(y)^{1/2}$:
1. *(Density-weighted positivity)*
   $$\frac{1}{2}\iint_{S \times S} \frac{\rho(x)\rho(y)}{|x - y|}\,\tilde{G}_M(a_\lambda, b_\lambda)\,dx\,dy = \frac{1}{4\pi}\sum_{\ell=1}^R \lambda_\ell \int_{\mathbb{R}^2} \frac{1}{|\mathbf{k}|}\left|\int_S \rho(x)\,\Phi_\ell\!\left(\frac{|\mathbf{k}|}{\lambda \rho(x)^{1/2}}\right) e^{-i\mathbf{k}\cdot x}\,dx\right|^2 d^2\mathbf{k} \ge 0. \tag{3.4}$$
2. *(Density-matrix-weighted positivity)* For every 1-RDM $0 \le \gamma_1 \le 1$ (with spectral decomposition $\gamma_1(x, y) = \sum_i n_i \psi_i(x)\psi_i^*(y)$, $0 \le n_i \le 1$, $\sum_i n_i |\psi_i(x)|^2 = \rho(x)$),
   $$\frac{1}{2}\iint_{S \times S} \frac{|\gamma_1(x, y)|^2}{|x - y|}\,\tilde{G}_M(a_\lambda, b_\lambda)\,dx\,dy = \frac{1}{4\pi}\sum_{\ell=1}^R \lambda_\ell \sum_{i, j} n_i n_j \int_{\mathbb{R}^2} \frac{1}{|\mathbf{k}|}\left|\int_S \psi_i(x)\psi_j^*(x)\,\Phi_\ell\!\left(\frac{|\mathbf{k}|}{\lambda \rho(x)^{1/2}}\right) e^{-i\mathbf{k}\cdot x}\,dx\right|^2 d^2\mathbf{k} \ge 0. \tag{3.5}$$

*Proof.* First verify absolute integrability for Fubini's theorem. In polar coordinates $|\mathbf{k}| = k$, Cauchy–Schwarz in $k$ gives
$$\int_0^\infty \left|\Phi_\ell\!\left(\frac{k}{\lambda\rho(x)^{1/2}}\right)\right|\left|\Phi_\ell\!\left(\frac{k}{\lambda\rho(y)^{1/2}}\right)\right| dk \le \lambda\,\rho(x)^{1/4}\rho(y)^{1/4}\,\|\Phi_\ell\|_{L^2(\mathbb{R}_+)}^2.$$
Therefore,
$$\int_{\mathbb{R}^2} \frac{1}{|\mathbf{k}|}\left(\int_S \rho(x)\left|\Phi_\ell\!\left(\frac{|\mathbf{k}|}{\lambda\rho(x)^{1/2}}\right)\right| dx\right)^2 d^2\mathbf{k} \le 2\pi \lambda \|\Phi_\ell\|_{L^2(\mathbb{R}_+)}^2 \left(\int_S \rho(x)^{5/4}\,dx\right)^2 < \infty,$$
because $\int \rho^{5/4} \le (\int \rho)^{1/2}(\int \rho^{3/2})^{1/2} < \infty$ by Cauchy–Schwarz. For (3.5), note similarly that $\sum_{i,j} n_i n_j |\psi_i(x)\psi_j^*(x)||\psi_i(y)\psi_j^*(y)| = (\sum_i n_i |\psi_i(x)||\psi_i(y)|)^2 \le \rho(x)\rho(y)$, so the exact same $L^{5/4}$ bound justifies Fubini's theorem and Tonelli interchange of $\sum_{i,j}$ with $\int d^2\mathbf{k}$. Expanding the squared modulus and integrating over the angle of $\mathbf{k}$ using $\frac{1}{2\pi}\int_0^{2\pi} e^{-i k |x-y| \cos\theta}\,d\theta = J_0(k |x - y|)$ and substituting $u = k |x - y|$ yields (3.4) and (3.5) identically. $\square$

*Remark (Relation to signed 3D auxiliary measures $\nu \ne \mu$).* In 3D embedding, replacing $\eta_\lambda$ by $\eta_{\nu,\lambda} = \int \rho(x)\nu_{x,\lambda}\,dx$ for any 3D radial signed measure $\nu$ with $\int_{\mathbb{R}^3} \nu = 1$ adds $D_3(\eta_{\nu,\lambda} - \eta_{\mu,\lambda}, \eta_{\nu,\lambda} - \eta_{\mu,\lambda}) = \frac{1}{4\pi^2}\int_{-\infty}^\infty \frac{ds}{1+s^2}\int_{\mathbb{R}^2} \frac{1}{|\mathbf{k}|}|\int \rho(x)\hat{\delta}(\sqrt{1+s^2}|\mathbf{k}|/(\lambda\rho^{1/2})) e^{-i\mathbf{k}\cdot x}\,dx|^2 d^2\mathbf{k}$ (with $\delta = \nu - \mu$, $\hat{\delta}(0) = 0$) to $\psi_\mu$. Every such 3D signed-$\nu$ shift is therefore a positive superposition of rank-1 terms of the 2D Bessel PSD family (3.4).

### Proposition 3.3 (Reduction to the Rescaled 2D Control Inequality)
Let $g : (0, \infty) \to [0, \infty)$ be measurable with $I_2[g] := 2\pi \int_0^\infty g(a)\,da < \infty$, and let $\tilde{G}_M$ be of the form (3.3).
1. *(Universal $C_2$)* If for all $a, b > 0$,
   $$\left(\frac{a}{b}\right)^2 g(a) + \left(\frac{b}{a}\right)^2 g(b) \ge \psi_\mu(a, b) + \tilde{G}_M(a, b), \tag{3.6}$$
   then $C_2 \le 2\sqrt{I_2[g]\,D_3(\mu, \mu)}$.
2. *(Exchange-only $C_{2,\mathrm{x}}$)* If for all $a, b > 0$,
   $$\left(\frac{a}{b}\right)^2 g(a) + \left(\frac{b}{a}\right)^2 g(b) \ge 1 - a - b + \tilde{G}_M(a, b), \tag{3.7}$$
   then $C_{2,\mathrm{x}} \le 2\sqrt{I_2[g]}$.

*Proof.*
For (1), subtract (3.4) from (2.1) and apply (3.6) with $a = a_\lambda, b = b_\lambda$. Since $\rho(x)\rho(y) = a_\lambda^2 b_\lambda^2 / (\lambda^4 |x - y|^4)$,
$$\frac{1}{2}\iint \frac{\rho(x)\rho(y)}{|x - y|}\big(\psi_\mu(a_\lambda, b_\lambda) + \tilde{G}_M(a_\lambda, b_\lambda)\big)\,dx\,dy \le \frac{1}{2\lambda^4}\iint \frac{a_\lambda^4 g(a_\lambda) + b_\lambda^4 g(b_\lambda)}{|x - y|^5}\,dx\,dy.$$
By symmetry in $(x, y)$ and polar substitution $r = |x - y|$, $a = \lambda r \rho(x)^{1/2}$ ($dr = da / (\lambda \rho(x)^{1/2})$),
$$\frac{1}{\lambda^4}\int_S \int_0^\infty \frac{a^4 g(a)}{r^5}\,2\pi r\,dr\,dx = \frac{2\pi}{\lambda}\int_S \rho(x)^{3/2}\left(\int_0^\infty g(a)\,da\right) dx = \frac{I_2[g]}{\lambda}\int_{\mathbb{R}^2} \rho(x)^{3/2}\,dx.$$
Thus $W[\Psi] \ge -\big(\lambda D_3(\mu, \mu) + I_2[g]/\lambda\big)\int \rho^{3/2}$. Choosing $\lambda = \sqrt{I_2[g] / D_3(\mu, \mu)}$ gives $C_2 \le 2\sqrt{I_2[g]\,D_3(\mu, \mu)}$.

For (2), start from $-E_{\mathrm{x}}[\gamma_1] = \frac{1}{2}\iint \frac{|\gamma_1(x, y)|^2}{|x - y|}\,dx\,dy$. Because $0 \le \gamma_1 \le 1$ implies $\gamma_1^2 \le \gamma_1$ and hence $\int_{\mathbb{R}^2} |\gamma_1(x, y)|^2\,dy \le \rho(x)$, we have
$$\frac{1}{2}\iint |\gamma_1(x, y)|^2 \frac{a_\lambda + b_\lambda}{|x - y|}\,dx\,dy = \lambda \iint |\gamma_1(x, y)|^2 \rho(x)^{1/2}\,dx\,dy \le \lambda \int_{\mathbb{R}^2} \rho(x)^{3/2}\,dx.$$
Subtracting this bound and the nonnegative quantity (3.5) from $-E_{\mathrm{x}}[\gamma_1]$ yields
$$-E_{\mathrm{x}}[\gamma_1] \le \lambda \int \rho^{3/2} + \frac{1}{2}\iint_{S \times S} \frac{|\gamma_1(x, y)|^2}{|x - y|}\,\big(1 - a_\lambda - b_\lambda + \tilde{G}_M(a_\lambda, b_\lambda)\big)\,dx\,dy.$$
Since $0 \le |\gamma_1(x, y)|^2 \le \rho(x)\rho(y)$ (from positivity of the $2 \times 2$ submatrix of $\gamma_1 \ge 0$) and the LHS of (3.7) is nonnegative, (3.7) implies $[1 - a_\lambda - b_\lambda + \tilde{G}_M(a_\lambda, b_\lambda)]_+ \le (a_\lambda/b_\lambda)^2 g(a_\lambda) + (b_\lambda/a_\lambda)^2 g(b_\lambda)$. Bounding $|\gamma_1(x, y)|^2 \le \rho(x)\rho(y)$ on the positive part and repeating the polar integral above gives $-E_{\mathrm{x}}[\gamma_1] \le (\lambda + I_2[g]/\lambda)\int \rho^{3/2}$; choosing $\lambda = \sqrt{I_2[g]}$ gives $C_{2,\mathrm{x}} \le 2\sqrt{I_2[g]}$. $\square$

---

## 4. Proof of Theorem 2 (Sharp Closed-Form 2D Uniform Electron Gas Bounds)

Consider a uniform 2D density $\rho \equiv \rho_0$ (or equivalently, the thermodynamic limit of a 2D jellium system at unit density $\rho_0 = 1$). Then $a_\lambda = b_\lambda = \lambda |x - y|$ identically on the diagonal, so in Lemma 2.2 the second term of (2.1) per unit area reduces to the exact 1D parallel-plate slab energy difference $D_3(\delta_0(z), \delta_0(z)) - D_3(\bar{\mu}_\lambda, \bar{\mu}_\lambda)$, where $\bar{\mu}(z) := \int_{\mathbb{R}^2} \mu(x, z)\,dx$ is the symmetric 1D $z$-projection of $\mu$:
$$E_{\mathrm{slab}}[\mu] := \pi \iint_{\mathbb{R}^2} |z - z'|\,\bar{\mu}(z)\bar{\mu}(z')\,dz\,dz' = 4\pi \int_0^\infty Q_\mu(z)\big(1 - Q_\mu(z)\big)\,dz, \qquad Q_\mu(z) := \int_z^\infty \bar{\mu}(t)\,dt.$$
Optimizing over the smearing scale $\lambda > 0$ yields the exact uniform-density bound
$$-c_{\mathrm{UEG}}(1, 2) \le 2\sqrt{E_{\mathrm{slab}}[\mu]\,D_3(\mu, \mu)}. \tag{4.1}$$

Consider the one-parameter family of nonnegative radial probability densities supported on the unit 3D ball,
$$\mu_\alpha(r) = \frac{15}{4\pi(5 - 3\alpha)}(1 - \alpha r^2)\,\mathbf{1}_{r \le 1}, \qquad \alpha \in [0, 1].$$
1. **3D Self-Energy $D_3(\mu_\alpha, \mu_\alpha)$:** The enclosed charge inside radius $r \le 1$ is $M_\alpha(r) = \frac{5 r^3 - 3\alpha r^5}{5 - 3\alpha}$. By Gauss's law,
   $$D_3(\mu_\alpha, \mu_\alpha) = \frac{1}{2}\int_0^\infty \frac{M_\alpha(r)^2}{r^2}\,dr = \frac{1}{2}\left(\frac{5 - \frac{30}{7}\alpha + \alpha^2}{(5 - 3\alpha)^2} + 1\right).$$
2. **1D Slab Energy $E_{\mathrm{slab}}[\mu_\alpha]$:** Integrating over $r_\perp^2 \le 1 - z^2$ gives $\bar{\mu}_\alpha(z) = \frac{15}{4(5 - 3\alpha)}\big((1 - z^2) - \frac{\alpha}{2}(1 - z^4)\big)\mathbf{1}_{|z|\le 1}$, hence on $[0, 1]$:
   $$Q_\alpha(z) = \frac{15}{4(5 - 3\alpha)}\left[\left(\frac{2}{3} - \frac{2\alpha}{5}\right) + \left(\frac{\alpha}{2} - 1\right) z + \frac{1}{3} z^3 - \frac{\alpha}{10} z^5\right], \qquad Q_\alpha(0) = \frac{1}{2},\; Q_\alpha(1) = 0.$$
- Setting $\alpha = 0$ (uniform 3D ball): $D_3 = \frac{3}{5}$, $E_{\mathrm{slab}} = \frac{18\pi}{35}$, and (4.1) gives
  $$-c_{\mathrm{UEG}}(1, 2) \le 2\sqrt{\frac{18\pi}{35}\cdot\frac{3}{5}} = 6\sqrt{\frac{6\pi}{175}} \approx 1.96916808.$$
- Setting $\alpha = \frac{2}{5}$: $D_3 = \frac{1565}{2527}$, $E_{\mathrm{slab}} = \frac{41530\pi}{83391}$, and (4.1) gives
  $$-c_{\mathrm{UEG}}(1, 2) \le \sqrt{\frac{259\,977\,800\,\pi}{210\,729\,057}} \approx 1.96870596.$$
Both exact rational identities are also independently re-checked inside `verify_all.py`. $\square$

---

## 5. Proof of Theorem 3A (Closed-Form Analytic 2D Exchange-Only Bound)

Take $\tilde{G}_M \equiv 0$ in Proposition 3.3(2) and define the continuous piecewise-polynomial control function
$$g(a) := \begin{cases} \dfrac{1}{2} - a, & 0 < a \le \dfrac{1}{3}, \\[6pt] \dfrac{9}{16}(1 - a)^3, & \dfrac{1}{3} \le a \le 1, \\[6pt] 0, & a \ge 1. \end{cases}$$
Its integral is
$$\int_0^\infty g(a)\,da = \int_0^{1/3}\left(\frac{1}{2} - a\right)da + \frac{9}{16}\int_{1/3}^1 (1 - a)^3\,da = \frac{1}{9} + \frac{1}{36} = \frac{5}{36},$$
so $I_2[g] = 2\pi \cdot \frac{5}{36} = \frac{5\pi}{18}$ and $2\sqrt{I_2[g]} = \frac{\sqrt{10\pi}}{3} \approx 1.86833041$.

It remains to verify $a^4 g(a) + b^4 g(b) \ge a^2 b^2(1 - a - b)$ for all $0 < a \le b$ with $a + b \le 1$:
- **Case 1 ($0 < a \le b \le \frac{1}{3}$):** Direct algebraic factorization gives
  $$a^4\!\left(\frac{1}{2} - a\right) + b^4\!\left(\frac{1}{2} - b\right) - a^2 b^2(1 - a - b) = \frac{1}{2}(a - b)^2(a + b)\Big[a(1 - 2a - b) + b(1 - 2b - a)\Big] \ge 0,$$
  since $2a + b \le 1$ and $2b + a \le 1$ on $[0, 1/3]^2$.
- **Case 2 ($\frac{1}{3} \le a \le b$, $a + b \le 1$):** By AM-GM, $\frac{9}{16}(a^4(1-a)^3 + b^4(1-b)^3) \ge \frac{9}{8} a^2 b^2 (1-a)^{3/2}(1-b)^{3/2}$. Setting $s = a + b \in [2/3, 1]$ and $t = 1 - s \in [0, 1/3]$, $(1-a)(1-b) = 1 - s + ab$ is minimized over $a, b \ge 1/3$ at $a = 1/3, b = s - 1/3$, giving $(1-a)(1-b) \ge \frac{2}{3}(t + \frac{1}{3})$. Squaring the desired inequality $\frac{9}{8}[\frac{2}{3}(t + \frac{1}{3})]^{3/2} \ge t$ reduces to
  $$\frac{3}{8}\left(t + \frac{1}{3}\right)^3 - t^2 = \frac{1}{72}(1 - 3t)\big(1 + 12 t - 9 t^2\big) \ge 0 \qquad \forall t \in [0, 1/3].$$
- **Case 3 ($0 < a \le \frac{1}{3} \le b \le 1 - a$):** Parameterize the trapezoid by $(u, v) \in [0, 1]^2$ via $a = \frac{u}{3}$ and $b = \frac{1 + (2 - u) v}{3}$ (so $1 - a - b = \frac{(1 - v)(2 - u)}{3}$). The exact degree-$(7, 7)$ polynomial
  $$Q_3(u, v) := 16\left[a^4\!\left(\frac{1}{2} - a\right) + \frac{9}{16} b^4(1 - b)^3 - a^2 b^2(1 - a - b)\right]$$
  expands in the bivariate Bernstein basis $\{B_{p, 7}(u) B_{q, 7}(v)\}_{0 \le p, q \le 7}$ with **all 64 exact rational Bernstein coefficients strictly nonnegative** ($\min b_{p,q} = 0$, attained only at $(u, v) = (1, 0)$, i.e., $(a, b) = (\frac{1}{3}, \frac{1}{3})$), verified in exact `Fraction` arithmetic inside `verify_all.py`. Since $B_{p,7}(u) B_{q,7}(v) \ge 0$ on $[0, 1]^2$, $Q_3(u, v) \ge 0$ everywhere. $\square$

---

## 6. Exact Dyadic-Rational Verification Architecture (Theorems 1 and 3B)

To eliminate all floating-point error, discretization gaps, and unbounded-domain truncation heuristics, both Theorem 1 ($C_2$) and Theorem 3B ($C_{2,\mathrm{x}}$) are certified by the standalone pure-Python standard-library verifier `verify_all.py` (`python3 -IS verify_all.py`, importing only `fractions`, `json`, `math`, `os`, `sys`, `time`).

### 6.1 Exact Dyadic Outward-Rounded Arithmetic and $\pi$ Enclosure
Every real value is enclosed in an exact dyadic rational interval $[\text{lo}/2^S, \text{hi}/2^S]$ with $S = 160$ ($\text{ulp} = 2^{-160} \approx 6.8 \times 10^{-49}$), using arbitrary-precision Python integers with provably outward floor/ceiling shifts (`>> S`) and exact integer square roots (`math.isqrt`). The constant $\pi$ is rigorously enclosed to width $< 10^{-48}$ via Machin's alternating-series identity $\frac{\pi}{4} = 4\arctan\frac{1}{5} - \arctan\frac{1}{239}$.

### 6.2 Exact Certificate Representation and Exact Integral $I_2[g]$
Each certificate stores exact rational parameters:
- For Theorem 1: the 2-ball radial probability measure $\mu = \frac{2}{5}\,\mathrm{ball}_{3/5} + \frac{3}{5}\,\mathrm{ball}_1$ (with exact self-energy $D_3(\mu, \mu) = \frac{2219}{3125}$).
- Exact positive rational scale $\beta > 0$, positive weights $\lambda_\ell > 0$, and rational generalized-Laguerre vectors $u_{\ell, j} \in \mathbb{Q}$ defining $\Phi_\ell(q) = \sum_{j=0}^{D-1} u_{\ell, j}(2\beta q) L_j^{(2)}(2\beta q) e^{-\beta q}$ (expanded in exact `Fraction` arithmetic into monomials $\sum_{m=1}^D c_{\ell, m} q^m e^{-\beta q}$). Because $\lambda_\ell > 0$ and every term has $m \ge 1$, PSD positivity of $\tilde{G}_M$ holds by construction.
- Rational grid nodes $0 < \delta = a_0 < \delta_1 = a_1 < \dots < a_N = L$ and rational values $g_k = g(a_k) \ge 0$ with a flat shoulder $g_0 = g_1$ on $(0, \delta_1]$, extended piecewise-linearly on $[\delta, L]$, and on $[L, \infty)$ by $g(a) = g_N (L/a)^2 = c_{\mathrm{tail}}/a^2$ (Theorem 1) or $g(a) \equiv 0$ with $g_k = 0$ for $a_k \ge L_{\mathrm{supp}}$ (Theorem 3B). Hence $I_2[g]/(2\pi)$ is an **exact rational number** with zero quadrature error.

### 6.3 Exact $L^2$-Sobolev, Agmon, Hessian, and Third-Derivative Bounds
For each $\Phi_\ell$, exact `Fraction` inner products compute $N_{0,\ell} = \|\Phi_\ell\|_{L^2}^2$, $N_{1,\ell} = \|\Phi_\ell'\|_{L^2}^2$, $N_{2,\ell} = \|\Phi_\ell''\|_{L^2}^2$, $W_{2,\ell} = \|q(1+q)\Phi_\ell\|_{L^2}^2$, $Q_{1,\ell} = \|q\Phi_\ell'\|_{L^2}^2$, $H_{2,\ell} = \|2q\Phi_\ell' + q^2\Phi_\ell''\|_{L^2}^2$, and $H_{3,\ell} = \|6q\Phi_\ell' + 6q^2\Phi_\ell'' + q^3\Phi_\ell'''\|_{L^2}^2$. Since $|J_0(u)| \le 1$, Cauchy–Schwarz, Agmon's 1D Sobolev inequality $\|\Phi_\ell'\|_\infty \le (2\|\Phi_\ell'\|_2\|\Phi_\ell''\|_2)^{1/2}$, and $\|(1+q)^{-1}\|_{L^2(\mathbb{R}_+)} = 1$ yield exact rational upper bounds on constants $K_0, K_{\mathrm{ratio}}, K_1, K_{11}, K_{20}, K_{30}, K_{21}$ such that for all $0 < a \le b < \infty$:
$$|\tilde{G}_M(a, b)| \le K_0\sqrt{a b}, \qquad |\tilde{G}_M(a, b)| \le K_{\mathrm{ratio}}\frac{a^2}{b}, \tag{6.1}$$
$$|\partial_a \tilde{G}_M| \le K_1\sqrt{\frac{b}{a}}, \quad |\partial_b \tilde{G}_M| \le K_1\sqrt{\frac{a}{b}}, \quad |\partial_{ab}\tilde{G}_M| \le \frac{K_{11}}{\sqrt{ab}}, \quad |\partial_{aa}\tilde{G}_M| \le K_{20}\frac{\sqrt{b}}{a^{3/2}}, \quad |\partial_{bb}\tilde{G}_M| \le K_{20}\frac{\sqrt{a}}{b^{3/2}}, \tag{6.2}$$
$$|\partial_{aaa}\tilde{G}_M| \le K_{30}\frac{\sqrt{b}}{a^{5/2}}, \quad |\partial_{aab}\tilde{G}_M| \le \frac{K_{21}}{a^{3/2}\sqrt{b}}, \quad |\partial_{abb}\tilde{G}_M| \le \frac{K_{21}}{\sqrt{a}\,b^{3/2}}, \quad |\partial_{bbb}\tilde{G}_M| \le K_{30}\frac{\sqrt{a}}{b^{5/2}}. \tag{6.3}$$

### 6.4 Complete Coverage of $(0, \infty)^2$
By $(a, b)$-symmetry, it suffices to verify $\mathcal{F}(a, b) := (a/b)^2 g(a) + (b/a)^2 g(b) - \psi_0(a, b) - \tilde{G}_M(a, b) \ge 0$ on $\{0 < a \le b < \infty\}$, partitioned exhaustively into five regions:
1. **Region T1 ($0 < a \le b \le \delta_1$):** Since $g(a) = g(b) = g_0$, AM-GM gives LHS $\ge 2 g_0$, while $\psi_0 \le 1$ and (6.1) give RHS $\le 1 + K_0 \delta_1$. Certified by $2 g_0 \ge 1 + K_0 \delta_1$.
2. **Region T2 ($0 < a \le \delta$, $b \ge \delta_1$):** By (6.1), $|\tilde{G}_M(a, b)| \le K_{\mathrm{ratio}} \delta^2 / b$. For Theorem 1, LHS $\ge b^2 g(b)/\delta^2$ and RHS $\le 1 + K_{\mathrm{ratio}} \delta^2/\delta_1$. For Theorem 3B, we verify $a_k^2 \min(g_k, g_{k+1})/\delta^2 \ge 1 - a_k + K_{\mathrm{ratio}} \delta^2/a_k$ on each grid interval in $[\delta_1, L_{\mathrm{supp}}]$ (T2a) and $1 - L_{\mathrm{supp}} + K_{\mathrm{ratio}} \delta^2 / L_{\mathrm{supp}} \le 0$ for $b \ge L_{\mathrm{supp}}$ (T2b).
3. **Region T4 ($L \le a \le b < \infty$):** Introducing $u = 1/a, v = 1/b \in [0, 1/L]$, the entire unbounded quadrant maps to the compact square $[0, 1/L]^2$ with no singularity at $u = v = 0$. For Theorem 1 ($L \ge 2 r_{\max} \implies \psi_0 \equiv 0$), we verify $2 c_{\mathrm{tail}} \ge a b\,\tilde{G}_M(1/u, 1/v)$ directly on $[0, 1/L]^2$ via the exact underflow-free representation $(u/s)^{m-1}(v/s)^{k-1} P_{m+k}(x)/s^3$. For Theorem 3B, we verify $1 - 2 L + \tilde{G}_M(1/u, 1/v) \le 0$ directly on $[0, 1/L]^2$.
4. **Region T3 ($\delta \le a \le L$, $b \ge L$):** Mapping $v = 1/b \in [0, 1/L]$ turns the unbounded strip into compact boxes in $(a, v)$. For Theorem 1 we certify $c_{\mathrm{tail}} \ge a^2 (\psi_0(a, L) + \tilde{G}_M(a, 1/v))$ (using monotonicity $\psi_0(a, b) \le \psi_0(a, L)$); for Theorem 3B we certify $1 - a - L + \tilde{G}_M(a, 1/v) \le 0$.
5. **Region I (Compact triangle $\delta \le a \le b \le L$):** Covered by adaptive dyadic subdivision of every grid cell $[a_i, a_{i+1}] \times [a_j, a_{j+1}]$ ($i \le j$). On each box, $\mathcal{F} \ge 0$ is certified by any of five rigorous lower bounds: (i) fast universal (6.1) filter; (ii) direct $(u, v)$ box evaluation on the large-$b$ tail ($b_h \ge 10$) combined with the exact quasiconcave minimum $\min_{[b_l, b_u]} b^2 g(b) = \min(b_l^2 g(b_l), b_u^2 g(b_u))$ (valid since $(b^2 g(b))'' = 2(g + 2 b g')$ changes sign at most once, so any interior critical point with $g \ge 0$ is a maximum); (iii) exact reciprocal-convex $\min_{t \in [t_l, t_u]}(g_A t + g_B/t)$ lower bound on LHS minus underflow-free point+gradient+Hessian/3rd-order ((6.2)–(6.3)) upper bound on $\tilde{G}_M$; (iv) 2nd-order joint Taylor expansion of $\mathcal{L} - \psi_0 - \tilde{G}_M$ at the box midpoint, evaluating $\psi_0$ via its exact 3-term/17-term Laurent expansion and global-$C^3$ branch-hull Hessian enclosure (Lemma 2.3); or (v) the exact 4-corner minimum of the jointly concave lower bound $2\sqrt{g(a)g(b)} - \tilde{G}_M^{\mathrm{lin}}(a, b)$ minus remainder.

### 6.5 Summary of Certified Numerical Outputs

Executed verbatim via `python3 -IS verify_all.py` (see `verification_output.txt`; total wall time `337.51s`, Machin $\pi$ enclosure width `6.84e-49`):

| Theorem | Certificate Parameters | Exact Rational Integral / Ratio | Certified Bound | Region Coverage & Min Margin | Runtime |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Theorem 1 ($C_2$)** | $\mu = \frac{2}{5}\mathrm{ball}_{3/5} + \frac{3}{5}\mathrm{ball}_1$ ($D_3 = \frac{2219}{3125}$); $\beta = \frac{3}{10}$, $D = 10$, rank $8$; grid $N = 151$ on $[\frac{1}{4000}, 60]$ | $\dfrac{I_2}{2\pi} = \dfrac{28\,697\,309\,783}{112\,000\,000\,000}$ | **$C_2 \le 2.13838132$** | T1 (`+4.00e-03`), T2 (`+4.93e-01`), T4 (`1` box, `+1.46e-01`), T3 (`7,120` boxes, `+7.01e-08`), Region I (`92,682` boxes, `max_depth=6`, min margin `+1.07e-07`) | `276.73s` |
| **Theorem 2A (2D UEG)** | Uniform 3D ball ($\alpha = 0$) | $4 D_3 E_{\mathrm{slab}}/\pi = \dfrac{216}{175}$ | **$-c_{\mathrm{UEG}}(1, 2) \le 1.96916809$** | Closed-form exact rational identity | `< 0.01s` |
| **Theorem 2B (2D UEG)** | Parabolic 3D smearing ($\alpha = \frac{2}{5}$) | $4 D_3 E_{\mathrm{slab}}/\pi = \dfrac{259\,977\,800}{210\,729\,057}$ | **$-c_{\mathrm{UEG}}(1, 2) \le 1.96870597$** | Closed-form exact rational identity | `< 0.01s` |
| **Theorem 3A ($C_{2,\mathrm{x}}$)** | Piecewise cubic $g$, $\tilde{G}_M \equiv 0$ | $\dfrac{I_2}{2\pi} = \dfrac{5}{36}$ | **$C_{2,\mathrm{x}} \le 1.86833041$** | Exact identities (Cases 1–2) + all `64` exact Bernstein coeffs $\ge 0$ (Case 3) | `< 0.01s` |
| **Theorem 3B ($C_{2,\mathrm{x}}$)** | DM-weighted PSD $\beta = \frac{3}{20}$, $D = 10$, rank $8$; grid $N = 125$ on $[\frac{1}{10000}, 12]$ | $\dfrac{I_2}{2\pi} = \dfrac{12\,994\,169\,683}{112\,000\,000\,000}$ | **$C_{2,\mathrm{x}} \le 1.70759623$** | T1 (`+1.05e-01`), T2a (`+2.05e-04`), T2b (`+4.98e-02`), T4 (`1` box, `+2.30e+01`), T3 (`510` boxes, `+4.39e-02`), Region I (`24,034` boxes, `max_depth=5`, min margin `+2.88e-07`) | `60.77s` |
