# Self-Contained Analytic Derivations for Regime 2 ($`\kappa < 2.5`$, $`n \ge 132`$)

This companion document provides complete, self-contained mathematical derivations for every inequality, monotonicity reduction, box passage, Euler–Maclaurin remainder, Poisson shifted-line identity, and integration-by-parts (IBP) identity evaluated by the Regime 2 certification scripts in this directory, with explicit pointers to the matching code. It supplements Sections 5–6 of [PROOF.md](PROOF.md) so that every step of Regime 2 can be audited without consulting external notes or code comments.

Throughout this document, fix even $`n = 2m \ge 132`$, an interior slice $`2 \le c \le \lfloor (n - 3)/3 \rfloor`$, a strictly interior sample index $`j \in \mathcal{J}_{n,c} = \{c + 1, \dots, m - \lceil c/2 \rceil - \mathbf{1}_{c \text{ even}}\}`$, and
```math
\theta_c := \frac{c\pi}{n}, \quad \psi_j := \frac{j\pi}{n}, \quad \alpha_1 := \frac{(j+c)\pi}{n}, \quad r_1 := \sin\alpha_1, \quad r_2 := \sin\psi_j, \quad r_3 := \sin\theta_c,
```
```math
s_j := \frac{r_2}{r_1} \in (0, 1), \quad R_y := s_j^n, \quad R_z := \Bigl(\frac{r_3}{r_1}\Bigr)^n, \quad \kappa := 2\pi\frac{r_1 r_2}{r_3} < 2.5.
```
Set $`d := \gcd(c, j) \ge 1`$, $`q := c/d \ge 1`$, $`X := q^2 \kappa`$, and denote the unperturbed Theorem 4.2 integrand by
```math
F_{\mathrm{pure}}(w) := B^{\mathrm{pure}}(w)\, F_3^{\mathrm{pure}}(w), \qquad B^{\mathrm{pure}}(w) := 2 - Z - Z^{-1}, \qquad Z := (-1)^j w^{-1},
```
```math
F_3^{\mathrm{pure}}(w) := \prod_{\mathrm{small}}(1 - u_k Z)\prod_{\mathrm{large}}(1 - u_k^{-1} Z^{-1}), \qquad u_k := (-1)^j R_z^{-1}(1 - s_j e^{i\eta_k})^n, \qquad a_k := u_k^{-1}.
```

---

## 1. Universal Regime 2 Reductions & Monotonicity (Lemma R2.1; `analyst/certify_R2_1_and_2A_iv.py`)

### 1.1 Angle and Root-Separation Monotonicity
Because $`j \ge c + 1`$, we have $`\theta_c < \psi_j < \alpha_1 < \pi/2`$ (note $`\alpha_1 \le \pi/2`$ for all $`j \in \mathcal{J}_{n,c}`$; when $`\alpha_1 > \pi/2`$, $`r_1 = \sin(\pi - \alpha_1)`$ and $`\psi_j > \theta_c`$ still yield $`\kappa \ge 2\pi \sin\alpha_1 > 2.5`$ once $`\alpha_1 \ge 0.409284`$, so every Regime 2 point satisfies $`\alpha_1 < \pi/2`$ automatically). Since $`\sin\psi_j > \sin\theta_c`$,
```math
\sin\alpha_1 = \frac{\kappa \sin\theta_c}{2\pi \sin\psi_j} < \frac{\kappa}{2\pi} < \frac{2.5}{2\pi} < \sin(0.409284).
```
Setting $`\alpha_{\max} := 0.409284`$, concavity of $`\sin x`$ on $`[0, \pi/2]`$ gives $`\frac{\sin x}{x} \ge S_\alpha := \frac{\sin\alpha_{\max}}{\alpha_{\max}} \ge 0.972314`$ for all $`x \in (0, \alpha_{\max}]`$, and $`2\theta_c < \alpha_1 < \alpha_{\max}`$ gives $`\theta_c < \alpha_{\max}/2`$.

1. **Bound on $`R_z`$ (`certify_R2_1_and_2A_iv.py:35-37`):** Since $`\alpha_1 > 2\theta_c`$, $`\frac{r_3}{r_1} < \frac{\sin\theta_c}{\sin(2\theta_c)} = \frac{1}{2\cos\theta_c} \le \frac{1}{2\cos(\alpha_{\max}/2)} < 1`$, which decreases strictly in $`n \ge N_0 = 132`$.
2. **Bounds on $`R_y`$ and $`R_z/R_y`$ (`certify_R2_1_and_2A_iv.py:39-51`):** By Lemma 4.1(2) (convexity of $`\cot x`$) with $`a_1 - j = c \ge 2`$ and $`\frac{\psi_j + \alpha_1}{2} < \alpha_1 < \alpha_{\max}`$, $`R_y \le \exp(-2\pi \cot\alpha_{\max})`$. Similarly, since $`j - c \ge 1`$ and $`\frac{\theta_c + \psi_j}{2} = \frac{\alpha_1}{2}`$,
   ```math
   \frac{R_z}{R_y} \le \exp\Bigl(-(j - c)\pi\cot\frac{\alpha_1}{2}\Bigr) \le \exp\Bigl(-\pi\cot\frac{\alpha_1}{2}\Bigr).
   ```
   Because $`x \cot x`$ is strictly decreasing on $`(0, \pi/2)`$ and $`\alpha_1 < \frac{\kappa}{2\pi S_\alpha}`$,
   ```math
   \pi\cot\frac{\alpha_1}{2} = \frac{2\pi}{\alpha_1}\Bigl(\frac{\alpha_1}{2}\cot\frac{\alpha_1}{2}\Bigr) \ge \frac{4\pi^2 S_\alpha}{\kappa}\Bigl(\frac{\alpha_{\max}}{2}\cot\frac{\alpha_{\max}}{2}\Bigr) =: \frac{C_{\exp}}{\kappa} \qquad (C_{\exp} \ge 37.8481).
   ```
3. **Uniform bound on $`\theta_c^{-1}(R_z/R_y)`$ (`certify_R2_1_and_2A_iv.py:55-66`):** Split $`\psi_j \le 2\theta_c`$ vs. $`\psi_j > 2\theta_c`$:
   - If $`\psi_j \le 2\theta_c`$, then $`\alpha_1/2 \le \frac{3}{2}\theta_c`$, so $`\pi\cot(\alpha_1/2) \ge c_\theta/\theta_c`$ with $`c_\theta = \frac{2\pi}{3}(\frac{\alpha_{\max}}{2}\cot\frac{\alpha_{\max}}{2})`$. Since $`y e^{-c_\theta y}`$ decreases for $`y \ge 1/c_\theta`$ and $`1/\theta_c > 1/\theta_{c,\max} > 1/c_\theta`$, the maximum occurs at $`\theta_c = \theta_{c,\max}`$.
   - If $`\psi_j > 2\theta_c`$, then $`r_3/r_2 < \frac{1}{2\cos\theta_c} \le r_{31,\max}`$ while $`\theta_c^{-1} \le \frac{n}{2\pi}`$, and $`n r_{31,\max}^n`$ decreases strictly for $`n \ge 132`$.
4. **Stretched-exponential decay inside $`c\kappa^2 < C_1 = 42`$ (`certify_R2_1_and_2A_iv.py:108-113`):** Since $`j \ge c + 1`$, $`2j^2 - c(j+c) = (2j+c)(j-c) > 0`$, hence $`\frac{j^2(j+c)^2}{c} > \frac{1}{2}(j+c)^3`$. Combining with $`\kappa \ge 2\pi S_\alpha^2 \frac{j(j+c)}{cn}`$ yields
   ```math
   42 > c\kappa^2 \ge \frac{4\pi^4 S_\alpha^4}{n^2}\frac{j^2(j+c)^2}{c} > \frac{2\pi^4 S_\alpha^4}{n^2}(j+c)^3 \implies \frac{\alpha_1}{2} = \frac{\pi(j+c)}{2n} \le K_{jc} n^{-1/3},
   ```
   where $`K_{jc} := \bigl(\frac{42}{2\pi^4 S_\alpha^4}\bigr)^{1/3}`$. Using $`\pi\cot(\alpha_1/2) \ge \frac{2(\alpha_{\max}/2)\cot(\alpha_{\max}/2)}{\alpha_1/2}`$ gives $`R_z/R_y \le \exp(-c_{\mathrm{se}} n^{1/3})`$ with $`c_{\mathrm{se}} \ge 3.16794`$. Since $`\frac{d}{dn}[n^p e^{-c n^{1/3}}] < 0`$ whenever $`n > (3p/c)^3`$, every power-times-exponential product $`n^p (R_z/R_y)^{1 - 1/n}`$ attains its worst case at the lower threshold $`N_0`$ once $`N_0 > (3p/c_{\mathrm{se,eff}})^3`$.

### 1.2 Sub-Regime 2A Mirror Pairing & Oscillation Bound (`certify_R2_1_and_2A_iv.py:124-309`)
On $`|w| = 1`$, write $`Z = e^{-i\psi}`$ so $`B^{\mathrm{pure}}(e^{i\phi}) = 4\sin^2(\psi/2) \ge 0`$. Pairing small roots $`\eta_m^- = \pm(\theta_c - \frac{2m\pi}{n})`$ with mirror large roots $`\eta_m^+ = \pm(\theta_c + \frac{2m\pi}{n})`$ ($`1 \le m \le \lfloor c/2 \rfloor`$) cancels the linear-in-$`m`$ phase drift: because
```math
\Bigl|\frac{1 - s_j e^{i\eta_m^\pm}}{r_3/r_1}\Bigr|^2 = 1 \pm \frac{2\kappa}{\pi\sin\theta_c}\sin\Bigl(\theta_c \pm \frac{m\pi}{n}\Bigr)\sin\frac{m\pi}{n},
```
splitting at $`m \le f c`$ ($`f = 0.26`$) gives $`|u_m| \le e^{-a_1 \kappa m}`$ ($`a_1 = \gamma_{\mathrm{ext}}(1-f)`$) on $`m \le f c`$, exponential tail $`S_2 + S_{\mathrm{mid}}`$ on $`m \in (f c, c/2]`$, and $`(1 + c_{\mathrm{int}} L / N_0)^{-N_0/2}`$ monotonicity in $`n \ge N_0`$ on $`m > c/2`$ (`S_int`), certifying $`|\arg F_3^{\mathrm{pure}}| \le B_{2A} \le 1.332945 < \pi/2`$.

For the boundary perturbation $`\Delta_B = B - B^{\mathrm{pure}}`$, the key monotonicity is $`\frac{\max_{|w|=1}|F_3^{\mathrm{pure}}|}{\min_{|w|=1}|F_3^{\mathrm{pure}}|} \le \exp(C_{\mathrm{osc,tot}}/\kappa + c_{\mathrm{osc}})`$. Using the elementary inequality $`\coth(x/2) \le 1 + 2/x`$ and observing that $`\frac{d}{dx}[x\log(1 + 2/x)] = \log(1 + 2/x) - \frac{2}{x + 2} > 0`$ for all $`x > 0`$, every decreasing-integrand sum satisfies
```math
\sum_{m=1}^{\infty} \log\coth\Bigl(\frac{a m}{2}\Bigr) \le \log\coth\Bigl(\frac{a}{2}\Bigr) + \frac{1}{a}\int_0^\infty \log\coth\Bigl(\frac{t}{2}\Bigr)\,dt \le \frac{a_{\max}\log(1 + 2/a_{\max}) + \pi^2/4}{a}.
```
Applying this to small roots $`m \le f c`$ ($`a = a_1 \kappa`$) and large roots $`m \le n/6`$ ($`a = a_{\mathrm{lg}1}\kappa`$, with $`m > n/6`$ bounded by the constant $`\mathrm{osc\_const\_lg2}`$) gives $`C_{\mathrm{osc,tot}} \le 21.175 < 37.561 \le C_{\mathrm{exp,pert}}`$. Thus $`\exp(-(C_{\mathrm{exp,pert}} - C_{\mathrm{osc,tot}})/\kappa)`$ is strictly increasing in $`\kappa \in (0, 2.5]`$ and takes its worst case at $`\kappa = 2.5`$, certifying $`\mathrm{margin}_{2A} \ge +0.220613`$.

---

## 2. Sub-Regime 2C-Upgrade ($`c q \kappa \le 0.90`$; `analyst/certify_R2_3_iv.py`)

### 2.1 Passage to Box Parameters & Shifted-Line Poisson Bound on $`W_0`$ (`certify_R2_3_iv.py:35-85`)
From $`c q \kappa \le C_2 = 0.90`$ and $`c \ge 2`$, we get $`\kappa \le 0.45`$ ($`q = 1`$) and $`\kappa \le 0.225`$ ($`q \ge 2`$). Since $`j \ge c + 1`$ (and $`j \ge 2c`$ when $`q = 1`$), $`n \ge 24\pi^2 S_{\mathrm{all}}^2 / 0.45 > 525`$ ($`q = 1`$) and $`n \ge 15\pi^2 S_{q2}^2 / 0.225 > 657`$ ($`q \ge 2`$).

Let $`\lambda_* \in (0, 1)`$ solve the saddle equation $`\frac{1}{q}\sum_{k=0}^{n-1} \frac{x_k}{1 + x_k} = g`$ ($`g = d = c/q`$, $`x_k := |a_k|^q \lambda_*^q`$), and set $`W_0 := \lambda_*^q \max_k |a_k|^q`$. Since the LHS increases strictly in $`\lambda_*`$, proving $`\frac{1}{q}\sum_k \frac{x_k(W)}{1+x_k(W)} > g`$ at $`W = W_{\mathrm{try}}`$ certifies $`W_0 < W_{\mathrm{try}}`$. Because $`|a_k|^q \ge \exp(-a_u (x_k/c)^2)`$ with $`a_u := C_2 \sec^2\alpha_b`$, Poisson summation on $`\sum_{m \in \mathbb{Z}} \frac{W e^{-a_u (m/c)^2}}{1 + W e^{-a_u (m/c)^2}}`$ splits into:
- The $`0`$-th Fourier mode $`I_m = \sqrt{\pi/a_u}\sum_{\ell=1}^{\infty} (-1)^{\ell-1} W^\ell/\sqrt{\ell}`$ (bounded by an alternating series of $`L = 120`$ terms plus remainder $`W^{121}/\sqrt{121}`$);
- The nonzero Poisson modes $`k \ne 0`$, shifted to $`\mathop{\mathrm{Im}} z = \pm y_{\mathrm{sh}} = \pm 0.80`$. On the strip $`|\mathop{\mathrm{Im}} z| \le y_{\mathrm{sh}}`$, poles of $`1 + W e^{-a_u z^2}`$ occur only where $`\mathop{\mathrm{Im}}(a_u z^2) = 2 a_u x y = \pm \pi(2r+1)`$, i.e., $`|x| \ge \frac{\pi}{2 a_u y_{\mathrm{sh}}}`$, where $`|W e^{-a_u z^2}| \le W \exp(a_u y_{\mathrm{sh}}^2 - \pi^2/(4 a_u y_{\mathrm{sh}}^2)) < 0.1 < 1`$ (`certify_R2_3_iv.py:65`). Thus the strip is **strictly pole-free**, and shifting each mode $`k \ne 0`$ gives remainder $`j_{\mathrm{err}} \le \frac{W e^{a_u y_{\mathrm{sh}}^2}}{d_{\min}}\sqrt{\frac{\pi}{a_u}}\frac{2 e^{-4\pi y_{\mathrm{sh}}}}{1 - e^{-4\pi y_{\mathrm{sh}}}}`$.
- Finite-$`n`$ truncation at $`|x| > \frac{\pi}{2\alpha_b}`$ gives $`t_{\mathrm{err}}`$.

Certifying $`I_m - j_{\mathrm{err}} - t_{\mathrm{err}} > 1`$ proves $`W_0 < 0.836`$ ($`q = 1`$) and $`W_0 < 0.832`$ ($`q \ge 2`$), and hence
```math
H_q := \frac{1}{q}\sum_{k=0}^{n-1} \frac{x_k}{(1 + x_k)^2} \ge \frac{1}{1 + W_0}\cdot\frac{1}{q}\sum_{k=0}^{n-1}\frac{x_k}{1 + x_k} = \frac{g}{1 + W_0} \ge 0.54466\, g.
```

### 2.2 Pólya–Szegő Positive-Root Bound, Negative-Binomial Non-$`q`$ Harmonics, and Polylogarithm Phase (`certify_R2_3_iv.py:90-410`)
- **Positive-root envelope (`certify_R2_3_iv.py:90-144`):** Since every factor $`1 + x_k e^{i\theta}`$ of $`F_{\mathrm{main}}(e^{i\theta})`$ has $`x_k > 0`$, elementary differentiation of $`\log|1 + x e^{i\theta}| - \log(1 + x)`$ and $`\arg(1 + x e^{i\theta}) - \frac{x}{1+x}\theta`$ shows that the ratios by $`\frac{x}{(1+x)^2}`$ achieve their universal extrema at $`x = 1`$:
  ```math
  4 H_q \log\cos\frac{\theta}{2} \le \mathop{\mathrm{Re}}\log\frac{F_{\mathrm{main}}(e^{i\theta})}{F_{\mathrm{main}}(1)} \le -2 H_q \sin^2\frac{\theta}{2}, \qquad \bigl|\mathop{\mathrm{Im}}\log F_{\mathrm{main}}(e^{i\theta})\bigr| \le 2 H_q\Bigl(2\tan\frac{\theta}{2} - \theta\Bigr).
  ```
  For $`H \ge 5.0`$, setting $`\theta_0 = (2.5/H)^{1/3}`$ gives a closed-form Gaussian lower bound $`\ge 0.53777`$; on $`[0.544, 5.0]`$, a 150-box Riemann enclosure certifies $`\mathrm{rat}_{\mathrm{main}}(H) \ge 0.473803`$.
- **Non-$`q`$ harmonics (`certify_R2_3_iv.py:156-291`):** Writing $`r = l q + s`$ ($`1 \le s \le q - 1`$), Cauchy's formula expresses the $`r`$-th Taylor coefficient of $`\log(F_{\mathrm{pure}}/F_{\mathrm{main}})`$ as a negative-binomial sum around the Stirling peak $`t_* = r(j/c + \delta_{\mathrm{shift}})`$. Using the exact Kullback–Leibler divergence $`D_{\mathrm{KL}}`$ from $`t_*`$, pairing opposite residues $`s`$ and $`q - s`$ avoids double-counting at $`k = 1`$, and for each block $`l \in \{0, \dots, 47\}`$ the function $`f(x) = x^{-3/2} W^x e^{-B/x}`$ has a unique maximum at $`x_{\mathrm{peak}} = \frac{\sqrt{2.25 + 4 B(-\log W)} - 1.5}{2(-\log W)}`$ (`max_f_on_interval`), while $`Z^{-1/2} e^{-M k^2/(x Z)}`$ is maximized over $`Z \in (0, C_2]`$ at $`\min(C_2, 2 M k^2/x)`$ (`phi_side`). Summing $`l = 0 \dots 47`$ plus geometric tails $`l \ge 48`$ certifies $`|R_{\mathrm{non-}q}| \le 0.174420`$.
- **Conjugate-pair phase (`certify_R2_3_iv.py:302-377`):** Using the exact series $`\frac{x}{(1-x)^2} = \sum_{m=1}^\infty m x^m`$ on $`x_k \le W_{\max} e^{-a_g u_k^2}`$ converts each Gaussian moment sum directly into convergent polylogarithms $`\mathop{\mathrm{Li}}_{p-1/2}(W_{\max})`$ and $`\mathop{\mathrm{Li}}_{p-1}(W_{\max})`$, certifying $`E_{\mathrm{phase}} \le 0.031812`$ ($`q = 1`$) and $`\le 0.014110`$ ($`q \ge 2`$).

---

## 3. Piece G2 ($`D = 0`$ Major Arcs; `algebra/certify_G2_D0.py`)

This section provides the complete derivation of every lemma in `algebra/certify_G2_D0.py`, including the thin $`q \ge 2`$ margin (`+0.00176348`).

### 3.1 Box Passage, Modulus, UHP Curvature, and Phase Laws (Lemma G2.1; `certify_G2_D0.py:87-179`)
In Box G2, $`d = \gcd(c, j) \ge 2`$, $`q = c/d \ge 1`$, $`p_0 = j/d`$ with $`\gcd(p_0, q) = 1`$, $`c\kappa^2 < 42`$, $`T := \frac{1}{2} c q \kappa = \frac{1}{2} d X \ge 0.425`$, and $`X = q^2\kappa \le 2.5`$ ($`q = 1`$) or $`X \le 2.0`$ ($`q \ge 2`$). Thus:
- For $`q \ge 2`$: $`\kappa = X/q^2 \le 0.50`$, forcing $`\alpha_1 < 0.02537\pi`$.
- For $`q = 1`$: $`j \ge 2c`$ (since $`c \mid j`$ and $`j > c`$), so $`\sin\psi_j/\sin\theta_c \ge 2\cos\theta_c`$, forcing $`\sin\alpha_1 \le \frac{\kappa}{4\pi\cos\theta_c}`$ and $`\alpha_1 < 0.065\pi`$; moreover for $`c \ge 11`$, $`c\kappa^2 < 42 \implies \kappa < \sqrt{42/11} < 1.9541`$.

With $`x_k \in (-n/2, n/2]`$ ($`x_k - c/2 \in \mathbb{Z}`$), $`\eta(x) = \frac{2\pi x}{n}`$, and $`b(x) = \bigl(\frac{r_3/r_1}{1 - s_j e^{i\eta(x)}}\bigr)^n e^{-2\pi i \frac{j}{c}(x - c/2)} (-1)^j`$, the exact trigonometric identity
```math
Q(x) := \frac{|1 - s_j e^{i\eta(x)}|^2}{(r_3/r_1)^2} - 1 = \frac{4 r_1 r_2}{r_3^2}\sin\Bigl(\frac{\eta(x) + \theta_c}{2}\Bigr)\sin\Bigl(\frac{\eta(x) - \theta_c}{2}\Bigr)
```
yields:
1. **Explicit $`Q_{\min} > 0.20`$ cutoffs:** Since $`\psi_j \ge \theta_c`$ and $`\alpha_1 \ge 2\theta_c`$ (for $`q \ge 2`$), $`r_1 r_2 / r_3^2 \ge 2\cos\theta_c`$, so at $`x = \rho n`$, $`Q(\rho n) \ge 8\cos\theta_c \sin(\pi\rho + \theta_c/2)\sin(\pi\rho - \theta_c/2)`$. At $`\rho = 0.060`$ ($`q \ge 2`$) this exceeds $`0.2775 > 0.20`$; for $`q = 1`$ ($`j \ge 2c`$), $`r_1/r_3 \ge 3 - 4\sin^2\theta_c`$ and $`r_2/r_3 \ge 2\cos\theta_c`$, giving $`Q(0.050 n) \ge 0.5548 > 0.20`$. Consequently every root with $`|x| \ge \rho n`$ has $`|b(x)|^q \le (1 + 0.20)^{-n/2} \le 1.20^{-66}`$, so the dead tail satisfies $`\sum_{Q \ge 0.20} |b(x_k)|^q \le 132 \cdot 1.20^{-66} < 0.000785`$.
2. **Quadratic modulus sandwich:** On $`[0, c/2]`$, $`0 \le -Q(x) \le u_{Q0,\max}`$, so $`-\frac{n}{2}\log(1 + Q(x)) \in [c_{\mathrm{in,lo}}, c_{\mathrm{in,hi}}]\, \frac{\kappa}{c}(\frac{c^2}{4} - x^2)`$; on $`[c/2, \rho n]`$ ($`Q < 0.20`$), $`\frac{n}{2}\log(1 + Q(x)) \in [c_{\mathrm{out,lo}}, c_{\mathrm{out,hi}}]\,\frac{\kappa}{c}(x^2 - \frac{c^2}{4})`$.
3. **Global UHP second-derivative bound:** For $`\beta(z) := b'(z)/b(z) = \frac{2\pi i s_j e^{2\pi i z/n}}{1 - s_j e^{2\pi i z/n}} - 2\pi i \frac{j}{c}`$, differentiating once gives
   ```math
   \beta'(z) = \frac{-4\pi^2}{n}\frac{s_j e^{2\pi i z/n}}{(1 - s_j e^{2\pi i z/n})^2}.
   ```
   For every $`z = x + i y`$ in the closed upper half-plane $`y \ge 0`$, $`|s_j e^{2\pi i z/n}| = s_j e^{-2\pi y/n} \le s_j < 1`$, so $`|1 - s_j e^{2\pi i z/n}| \ge 1 - s_j`$ and $`|\beta'(x + i y)| \le |\beta'(0)| = \frac{4\pi^2 s_j}{n(1 - s_j)^2}`$. Using $`1 - s_j = \frac{2\sin(\theta_c/2)\cos((\alpha_1 + \psi_j)/2)}{\sin\alpha_1}`$, we obtain uniformly on $`\mathbb{R} \times [0, \infty)`$:
   ```math
   |\beta'(x + i y)| \le \frac{2\kappa}{c}\cdot\frac{1}{\mathop{\mathrm{sinc}}(\theta_c/2)\cos^2\alpha_1} = C_{u''}\frac{2\kappa}{c}.
   ```
   In particular, for $`u(x) := q\log(\lambda |b(x)|)`$, $`|u''(x)| = q |\mathop{\mathrm{Re}}\beta'(x)| \le C_{u''}\frac{2q\kappa}{c}`$ everywhere on $`[0, n/2]`$.

### 3.2 Second-Order Euler–Maclaurin Remainder for Saddle $`\Lambda_*`$ & Curvature $`H_q^+`$ (Lemma G2.2; `certify_G2_D0.py:181-529`)
Let $`g \in \{\sigma, h\}`$ where $`\sigma(u) = (1 + e^{-u})^{-1}`$ and $`h(u) = \sigma'(u) = \frac{e^u}{(1+e^u)^2}`$. For any $`C^2`$ even function $`F(x) = g(u(x))`$ sampled at integer or half-integer grid points $`x_k`$ on $`[-L, L]`$ ($`L = \rho n`$), the second-order Euler–Maclaurin summation formula with periodic Bernoulli kernel $`P_2(x) = \frac{1}{2} B_2(\{x - x_0\})`$ ($`|P_2(x)| \le \frac{1}{12}`$ for integer grid; $`|P_2(x)| \le \frac{1}{12}`$ for half-integer grid as well via the midpoint rule) gives, since $`F'(0) = 0`$ by symmetry and $`F'(\pm L)`$ is absorbed into the $`Q \ge 0.20`$ boundary tail:
```math
\Bigl|\frac{1}{q}\sum_{|x_k| \le L} g(u(x_k)) - \frac{1}{q}\int_{-L}^{L} g(u(x))\,dx\Bigr| \le \frac{1}{6q}\int_0^{L} \Bigl|g''(u(x))\, u'(x)^2 + g'(u(x))\, u''(x)\Bigr|\,dx.
```
Substitute $`s = u(0) - u(x)`$ on $`[0, L]`$ where $`u(x)`$ is strictly decreasing and $`0 \le -u'(x) \le C_{u''}\frac{2q\kappa}{c} x`$ (since $`u'(0) = 0`$ and $`|u''| \le C_{u''}\frac{2q\kappa}{c}`$):
- **Term 1 ($`|g''(u)| u'(x)^2`$):** Write $`|u'(x)|\,dx = -du`$. For the second factor $`|u'(x)|`$, on $`x \le c/2`$ we have $`|u'(x)| \le C_{u''} q\kappa`$; on $`x \ge c/2`$, $`x^2 = \frac{c^2}{4} + \frac{c}{q\kappa c_{\mathrm{out,lo}}}(l_\Lambda - u)`$ gives $`|u'(x)| \le C_{u''} q\kappa \bigl(1 + \sqrt{\frac{2}{c_{\mathrm{out,lo}} T}}\sqrt{\max(0, l_\Lambda - u)}\bigr)`$ ($`l_\Lambda := \log\Lambda`$). Integrating against $`|g''(u)|\,|du|`$ gives
  ```math
  \frac{1}{6q}\int_0^L |g''(u)|\, u'(x)^2\,dx \le \frac{C_{u''}}{6}\kappa\Bigl(\int_{-\infty}^{\infty} |g''(u)|\,du + \sqrt{\frac{2}{c_{\mathrm{out,lo}} T}}\, J_{\sqrt{}}(g; l_\Lambda)\Bigr),
  ```
  where $`\int_{\mathbb{R}} |\sigma''(u)|\,du = 2\sigma'(0) = \frac{1}{2}`$, $`\int_{\mathbb{R}} |h''(u)|\,du = \frac{2}{3\sqrt{3}}`$, and $`J_{\sqrt{}}(g; l_\Lambda) := \int_0^\infty \sqrt{s}\,|g''(l_\Lambda - s)|\,ds`$ is enclosed in 50-digit `iv` over $`l_\Lambda \in [-0.75, 0.90]`$ by `cert_J_sqrt_iv` (`certify_G2_D0.py:188-225`).
- **Term 2 ($`|g'(u)|\,|u''(x)|`$):** Substituting $`x = \frac{c}{2} t`$ ($`dx = \frac{c}{2}\,dt`$) and $`|u''(x)| \le C_{u''}\frac{2q\kappa}{c}`$ gives
  ```math
  \frac{1}{6q}\int_0^L |g'(u(x))|\,|u''(x)|\,dx \le \frac{C_{u''}}{6}\kappa \int_0^{2L/c} |g'(u(\tfrac{c}{2}t))|\,dt,
  ```
  evaluated directly by `compute_em_disc_iv` (`certify_G2_D0.py:287-329`) on the 30 narrow $`T`$-bins $`[0.425, 14.0]`$ and bounded via the exact Fundamental Theorem of Calculus (splitting $`[0, 0.5] \cup [0.5, 1] \cup [1, 2L/c]`$) on the unbounded tail $`T \ge 14.0`$ (`certify_G2_D0.py:424-439`).

Dividing by $`d`$ gives $`\mathrm{disc}_{M}/d`$ (using $`\kappa/d \le \min(\kappa_{\mathrm{hi}}/d_{\min}, 2 T_b/(d_{\min}^2 q_{\min}^2))`$), bracketing $`\Lambda_*`$ on every bin and certifying $`H_q^+(\Lambda_*) \ge 0.59428`$ ($`q \ge 2`$) and $`H_{\mathrm{cont,end}} \ge 0.85844`$. Pre-widening every $`\Lambda`$-interval by $`e^{\pm \delta_{\mathrm{rad}}}`$ ($`\delta_{\mathrm{rad}} = 0.35\times 10^{-4}`$) transfers all bounds literally to the Pigeonhole-Annulus radius $`\tilde{\lambda}`$ (`certify_G2_D0.py:517-529`).

### 3.3 Conjugate-Pair Phase, $`\pi`$-Line Meromorphic Poisson Bound on $`\mathcal{R}_{\mathrm{non-}q}`$, Far Tail, and $`q \ge 2`$ Margin (`certify_G2_D0.py:534-1540`)
1. **$`P^2`$-monotone conjugate-pair phase (Lemma G2.3; `certify_G2_D0.py:534-715`):** Pairing $`\pm x_k`$ yields $`|E_{\mathrm{pair}, k} - 1| = \frac{\sin^2(q\delta\psi_k/2)}{\sinh^2(u_k/2) + \cos^2(\psi/2)}`$. Because $`\delta\psi_k`$ is proportional to $`\kappa = X/q^2`$, replacing $`\sin^2 P \le P^2`$ (never truncating at $`1`$) keeps the sum normalized by $`d = 2T/X`$ **strictly linear and increasing in $`X`$**, so the worst case occurs at the upper cap $`X = K_{\mathrm{G2}} = 2.0`$. On $`T \ge 22`$, splitting the inner integral at $`w = 8.8`$ ($`2w/T \le 0.80 \implies (1 - 2w/T)^{-1/2} \le \sqrt{5}`$ independent of $`T`$) and $`t \in [0, \sqrt{0.20}]`$ (where $`T^3 e^{-0.40 c_{\mathrm{in,lo}} T}`$ decreases strictly for $`T \ge 22`$) yields $`|\frac{1}{q}\log E_{\mathrm{phase}}| \le 0.0210522`$ on $`|\psi| \le 2\pi/3`$ for $`q \ge 2`$.
2. **$`\pi`$-line meromorphic Poisson bound on $`\mathcal{R}_{\mathrm{non-}q}`$ (Lemma G2.4; `certify_G2_D0.py:720-1155`):** Decomposing $`\log\prod_{k=0}^{n-1}(1 - a_k z_{\mathrm{var}}) = \frac{1}{q}\log G_q(\tilde{\Lambda} e^{i\psi}) + \mathcal{R}_{\mathrm{non-}q}(z_{\mathrm{var}})`$, step-$`q`$ Poisson summation on each ray $`\theta_t = \frac{(2t+1)\pi + \psi}{q}`$ followed by one integration by parts in $`z`$ removes the logarithmic branch cuts:
   ```math
   \sum_{\ell \ne 0} \int_{-L_0}^{L_0} \log\bigl(1 - \tilde{\lambda} b(x) e^{i\theta_t}\bigr) e^{2\pi i \ell x/q}\,dx = -\sum_{\ell \ne 0} \frac{q}{2\pi i \ell} \int_{-L_0}^{L_0} \frac{-\tilde{\lambda} b'(x) e^{i\theta_t}}{1 - \tilde{\lambda} b(x) e^{i\theta_t}} e^{2\pi i \ell x/q}\,dx + \text{(side-line } \pm L_0\text{)}.
   ```
   Set $`\log b(x + i y) = U(x, y) + i V(x, y)`$. Because $`U_x(x, y) = \mathop{\mathrm{Re}}\beta(x + i y) < 0`$ strictly on $`(0, n/2) \times [0, \infty)`$, the implicit function theorem defines a smooth level curve $`x_*(y)`$ along $`U(x_*(y), y) = -\log\tilde{\lambda}`$ with $`x_*'(y) = -U_y/U_x`$. By the Cauchy–Riemann equations ($`V_x = -U_y`$, $`V_y = U_x`$),
   ```math
   \frac{d}{dy}\, V(x_*(y), y) = V_x x_*'(y) + V_y = (-U_y)\Bigl(-\frac{U_y}{U_x}\Bigr) + U_x = \frac{U_x^2 + U_y^2}{U_x} < 0 \qquad (\forall y \ge 0).
   ```
   Since $`1 - \tilde{\lambda} b(z) e^{i\theta_t} = 0`$ holds iff $`U = -\log\tilde{\lambda}`$ and $`V \equiv -\theta_t \pmod{2\pi}`$, strict monotonicity of $`V(x_*(y), y)`$ certifies **exact pole counts** in the upper half-plane strip:
   - Shifting to $`y = H_\pi`$ (where $`-V(x_*(H_\pi), H_\pi) = \pi`$) on Case 1 rays ($`\theta_t \le 5\pi/6`$ for $`m = 0`$, $`\theta_t \le 0.72\pi`$ for $`m \ge 1`$) encloses **exactly 1 pole** (the $`V = -\theta_t`$ crossing), contributing the integrated residue $`\log(1 - e^{2\pi i x_p/q - 2\pi y_p/q})`$;
   - Shifting to $`y = H_{3\theta_t/4}`$ on Case 2 rays ($`\theta_t \in (0.72\pi, \pi]`$) encloses **exactly 0 poles**.
   Using $`U(x, y) \le (1 - C_{\mathrm{ratio}}\frac{\kappa}{c} y) U(x, 0) + C_\psi \kappa^2 y + C_{u''}\frac{\kappa}{c} y^2`$ and $`\sqrt{A}`$-rescaling for $`A = \frac{2\pi}{q} y_p`$ certifies $`|\mathcal{R}_{\mathrm{non-}q}| \le 0.115416`$ on $`|\psi| \le 1.25`$ and $`\le 0.333745`$ on $`|\psi| \le 2\pi/3`$.
3. **Far-tail decay & assembly of the `+0.00176348` margin (`certify_G2_D0.py:1158-1450`):** On $`|\psi| = \pi - \beta \in [2\pi/3, \pi]`$, replacing only the single near-zero ray $`\theta_{t_0} = \beta/q`$ by $`\pi/(3q)`$ restores $`|\mathcal{R}_{\mathrm{non-}q}| \le 0.333745`$ while multiplying each root by $`e^{f(u_k; q, \beta)} \le e^{f_{\max}(u_k)}`$ (proved via $`\frac{\sinh(qt)}{\sinh t} \ge q \ge \frac{\sin(q\theta)}{\sin\theta}`$), certifying $`c_{\mathrm{far}} \ge 0.85927`$ and $`\varepsilon_{\mathrm{far,disc}} \le 0.11787`$. Combining the Pólya–Szegő lower bound on $`|\psi| \le 1.25`$, the intermediate band $`[1.25, 2\pi/3]`$, the Chebyshev-mediant far tail $`[2\pi/3, \pi]`$, and subtracting $`E_{\mathrm{cubic}} \le 1.6158 \times 10^{-31}`$ (Lemma G2.7, Pigeonhole-Annulus using $`j - c = d(p_0 - q) \ge 2 \implies c_{\mathrm{se,G2}} \ge 6.5902`$) yields the certified lower bound
   ```math
   \frac{I_{\mathrm{full}}(\tilde{\lambda})}{L^1(\tilde{\lambda})} \ge +0.00176348 > 0 \qquad (\forall q \ge 2 \text{ in Box G2}),
   ```
   with the bottleneck attained at the lowest curvature $`H_q^+(\tilde{\Lambda}) \approx 0.59425`$ where $`\mathcal{R}_{\mathrm{non-}q}`$ is largest (while empirical finite-$`n`$ corners in Part B all exceed $`+0.979`$).

---

## 4. Piece G1 (Dirichlet Minor Arcs; `algebra/certify_G1_minor.py`)

### 4.1 Hubbard–Stratonovich Zero-Cancellation Duality Kernel (Lemma G1.1; `certify_G1_minor.py:72-311`)
On the unit circle $`|w| = 1`$, expanding $`\Phi^G(\phi; 1) = \arg F_3^G(e^{i\phi})`$ in Fourier harmonics $`r \ge 1`$ yields terms proportional to $`\frac{1}{r} D(t_r \pi\nu, \nu)`$ where $`t_r := \frac{r c \kappa}{2\pi D_r}`$, $`D_r := c\,\mathrm{dist}(r j/c, \mathbb{Z})`$, and $`\nu = D_r/d \ge 1`$. Writing the Gaussian factor $`e^{-\frac{1}{2}\varepsilon^2 Z^2}`$ via the Hubbard–Stratonovich expectation $`Z \sim \mathcal{N}(0, 1)`$ with $`\varepsilon := \sqrt{t/(\pi\nu)}`$ and pairing $+u$ with $-u$ cancels the $`O(1/(\pi\nu))`$ and $`O(u^2)`$ singularities identically:
```math
2\pi^2 \nu^2 D(t\pi\nu, \nu) = \mathbb{E}_{Z \sim \mathcal{N}(0, 1)}\bigl[Z^2 F(t, \varepsilon Z)\bigr], \qquad F(t, u) := \frac{8 t^2\bigl((t^2 + 1)(t^2 - 3) - u^4\bigr)}{D_1(t, u)\, D_2(t, u)},
```
where $`D_1 := ((t+u)^2+1)((t-u)^2+1) \ge \max(2t^2+1, 2u^2+1)`$ and $`D_2 := (t^2+(1+u)^2)(t^2+(1-u)^2) \ge \max(t^2(t^2+2), 2t^2(1+u^2))`$. Consequently, for **all** $`t > 0`$ and **all** $`u \in \mathbb{R}`$,
```math
|F(t, u)| \le \frac{8 t^2(t^4 + 2 t^2 + 3)}{(2t^2 + 1) t^2 (t^2 + 2)} + \frac{8 t^2 u^4}{(2u^2 + 1)\cdot 2t^2(1 + u^2)} \le 12 + 2 = 14.
```
This uniform global bound $`|F| \le 14`$ certifies the Gaussian tail $`|Z| > 7.0`$ ($`< 2 \times 10^{-9}`$), the small-$`t`$ bound $`H_D(t) \le 24.4591\, t^2`$ on $`t \le 0.05`$, the large-$`t`$ bound $`H_D(t) \le 8.45199 / t^2`$ on $`t \ge 12`$, and the compact-region centered-form enclosure on $`t \in [0.05, 12]`$ uniformly over all $`\nu \ge 1`$.

### 4.2 Continued-Fraction Box Passage, $`D_r^2`$-Cancellation, and $`m`$-Space Difference (Lemmas G1.2–G1.5; `certify_G1_minor.py:506-2968`)
1. **Symmetry normalization:** Since $`D_r`$ is invariant under $`j/c \mapsto (c - j)/c`$, set $`\alpha := \min(\{j/c\}, 1 - \{j/c\}) = [0; a_1, \dots, a_s] \in (0, 1/2]`$ with $`a_1 \ge 2`$ and $`a_s \ge 2`$.
2. **Exact $`D_r^2`$-cancellation identity (also kernel-verified in Lean 4 Core `BoundaryAndSample.lean`):** For every $`r \ge 1`$ with $`D_r > 0`$, substituting $`t_r = \frac{r c \kappa}{2\pi D_r}`$ gives identically
   ```math
   \frac{1}{4\pi^2}\frac{c}{r D_r^2} H_D(t_r) = \frac{t_r^2 H_D(t_r)}{c\kappa^2 r^3} \le \frac{U_{2H}}{c\kappa^2 r^3}, \qquad U_{2H} := \sup_{u > 0} u^2 H_D(u) \le 9.3423.
   ```
   Summing across all high continued-fraction levels $`k \ge k_2 + 1`$ via $`q_{k_2 + m} \ge F_{m+1} q_{k_2}`$ bounds `CONV + SEMI` simultaneously across all four minor-arc contrapositive branches using the convergent Fibonacci sum $`S_{\mathrm{fib}3} = \sum_{m \ge 1} F_{m+1}^{-3}`$, while backward Fibonacci monotonicity $`D_{k_2 + j} \ge F_{L-j+2} d`$ coupled with forward growth $`t_{k_2 + j} \ge F_{j+1}^2 t_{k_2}`$ bounds `REST(k)` unconditionally across all depths $`L \ge 1`$.
3. **Minor-arc contrapositive boxes (`B1`, `B2a`, `B2b`, `Case A`):** Every point in Box G1 fails at least one of the four inner Piece G3 inequalities ($`M = \frac{c}{r_0 D^2} \ge 10`$, $`r_0 \kappa \le 0.45`$, $`r_0^3 c\kappa^2 \le 60`$, $`\tau^2 = 4\pi^2 M t^2 \ge 45`$) at every convergent $`r_0 = q_k`$. Splitting by the largest level $`k_1`$ with $`t_{k_1} \le 1.50`$ (`B1`: $`k_1 = s - 1`$; `B2a`/`B2b`: $`k_1 \le s - 2`$; `Case A`: $`t_0 > 1.50`$) maps every $(n, c, j)$ into finitely many compact parameter boxes plus certified analytic tails, giving $`S^{\mathrm{Gauss}} + S_{k \ne 0} \le 1.25848`$.
4. **Finite-$`n`$ $`m`$-space difference & unit-circle perturbation (`certify_G1_minor.py:1940-2915`):** Comparing the exact finite-$`n`$ phase $`\Phi^{\mathrm{ex}}`$ to $`\Phi^G`$ term-by-term in $`m`$-space certifies $`|\Phi^{\mathrm{ex}} - \Phi^G| \le 0.277972`$, yielding $`|\Phi^{\mathrm{ex}}| \le 1.536448 < \pi/2`$. Finally, Lemma G1.5 applies the universal Regime 2 oscillation bound (using $`n\kappa_{\mathrm{trig}} \ge 15\pi^2 S_\alpha^2`$, zero reliance on $`c\kappa^2 \ge 42`$) to certify $`I_{\mathrm{full}}(1)/L^1(1) \ge +0.03355852 > 0`$.

---

## 5. Piece G3 ($`D \ne 0`$ Major Arcs; `analyst/certify_G3_ABC_full_iv.py`, `analyst/certify_G3_D_full_iv.py`)

In Box G3, $`r_0 j = c p_0 + D`$ ($`\gcd(p_0, r_0) = 1`$, $`D \ne 0`$), $`\tilde{c} := c/r_0 \ge 10 D^2`$, $`r_0\kappa \le 0.45`$, $`r_0^3 c\kappa^2 \le 60`$, $`\tilde{c}\tau^2 / D^4 \ge 40`$ ($`\tau := c r_0 \kappa`$), and $`c\kappa^2 < 42`$.

### 5.1 Complete Algebraic Proof of the $`(1-w)`$-Free Rational Kernels (Sub-Lemma G3.1)
On $`u \in [-L_n, L_n]`$ ($`L_n := \frac{n}{2c}`$), recall
```math
\zeta(u) := r_0 n \log\Bigl(\frac{r_3/r_1}{1 - s_j e^{2 i u \theta_c}}\Bigr) + i\pi r_0 j - 2\pi i c p_0\Bigl(u + \frac{1}{2}\Bigr), \qquad w(u) := s_j e^{2 i u \theta_c}.
```
Differentiating directly using $`w'(u) = 2 i \theta_c w(u)`$ and $`2\theta_c n = 2\pi c`$ gives
```math
\zeta'(u) = \frac{r_0 n \cdot 2 i \theta_c w}{1 - w} - 2\pi i c p_0 = \frac{2\pi i c\bigl((r_0 + p_0) w - p_0\bigr)}{1 - w} =: \frac{A(u)}{1 - w(u)}.
```
Differentiating $`\zeta'(u)`$ once more using $`A'(u) = 2\pi i c(r_0 + p_0)(2 i \theta_c w) = -4\pi c (r_0 + p_0)\theta_c w`$ yields
```math
\zeta''(u) = \frac{A'(1 - w) + A w'}{(1 - w)^2} = \frac{2\pi i c(2 i \theta_c w)\bigl[(r_0 + p_0)(1 - w) + ((r_0 + p_0) w - p_0)\bigr]}{(1 - w)^2} = \frac{-4\pi c r_0 \theta_c w}{(1 - w)^2} =: \frac{-B w}{(1 - w)^2},
```
where $`B := 4\pi c r_0 \theta_c`$. In particular, we have the exact algebraic relation
```math
A'(u)(1 - w(u)) = -B w(u) - A(u) w'(u) = -B w(u) - (2 i \theta_c) A(u) w(u).
```
From these three exact identities, every factor of $`(1 - w)`$ cancels algebraically in the first three IBP kernels:

1. **First kernel $`W_{1,\mathrm{fin}}`$:**
   ```math
   W_{1,\mathrm{fin}}(u) := -\frac{\zeta''(u)}{\zeta'(u)^2} = -\frac{-B w / (1 - w)^2}{A^2 / (1 - w)^2} = \frac{B w}{A^2}.
   ```
2. **Second kernel $`W_{2,\mathrm{fin}}`$:** Since $`\frac{\zeta''}{\zeta'^3} = -\frac{W_{1,\mathrm{fin}}}{\zeta'} = -\frac{B w(1 - w)}{A^3}`$, differentiating with the quotient rule and substituting $`A'(1 - w) = -B w - A w'`$ gives
   ```math
   W_{2,\mathrm{fin}}(u) := -\frac{d}{du}\Bigl(\frac{\zeta''}{\zeta'^3}\Bigr) = \frac{d}{du}\Bigl(\frac{B w(1 - w)}{A^3}\Bigr) = \frac{B w'(1 - 2w) A - 3 B w(1 - w) A'}{A^4}
   ```
   ```math
   = \frac{B w'(1 - 2w) A - 3 B w(-B w - A w')}{A^4} = \frac{3 B^2 w^2 + A B w'(1 + w)}{A^4} = \frac{3 B^2 w^2 + (2 i \theta_c) A B w(1 + w)}{A^4}.
   ```
3. **Third kernel $`W_{3,\mathrm{fin}}`$:** Writing $`\frac{W_{2,\mathrm{fin}}}{\zeta'} = \frac{3 B^2 w^2(1 - w) + (2i\theta_c) A B w(1 - w^2)}{A^5}`$, applying $`\frac{d}{du}`$ and again substituting $`A'(1 - w) = -B w - A w'`$ (and $`A'(1 - w^2) = (1 + w)(-B w - A w')`$) cancels $`(1 - w)`$ identically:
   ```math
   W_{3,\mathrm{fin}}(u) := \frac{d}{du}\Bigl(\frac{W_{2,\mathrm{fin}}}{\zeta'}\Bigr) = \frac{15 B^3 w^3 + 10(2i\theta_c) A B^2 w^2(1 + w) - 4\theta_c^2 A^2 B w(1 + 4w + w^2)}{A^6}.
   ```
These exact rational formulas match `W1_free`, `W2_free`, and `CW3_free_*` in `certify_G3_ABC_full_iv.py` and `certify_G3_D_full_iv.py`.

### 5.2 Complete Algebraic Proof of All Four Finite-$`n`$ IBP Identities (Sub-Lemma G3.2)
Fix $`u_0 \in (0, 0.52]`$, $`\Lambda := e^{-\mathop{\mathrm{Re}}\zeta(u_0)}`$, and $`z(u, \theta) := \Lambda e^{\zeta(u) + i\theta}`$. Because $`\mathop{\mathrm{Re}}\zeta(u)`$ is even and strictly decreasing on $`[0, L_n]`$, we have $`|z(u, \theta)| > 1`$ for $`|u| < u_0`$, $`|z(\pm u_0, \theta)| = 1`$, and $`|z(u, \theta)| < 1`$ for $`|u| > u_0`$. Write $`z(\pm u_0, \theta) = e^{i\alpha_\pm(\theta)}`$ where $`\alpha_\pm(\theta) := \mathop{\mathrm{wrap}}_{(-\pi, \pi]}(\mathop{\mathrm{Im}}\zeta(\pm u_0) + \theta)`$, and assume $`\alpha_\pm(\theta) \ne \pm\pi`$ (the non-hit condition enforced on every peak evaluation).

Define piecewise on $`[-L_n, L_n] \setminus \{\pm u_0\}`$:
```math
L_1(u, \theta) := \begin{cases} \log(1 + z^{-1}) & (|u| < u_0), \\ \log(1 + z) & (|u| > u_0), \end{cases} \qquad
M_E(u, \theta) := \begin{cases} \mathop{\mathrm{Li}}_2(-z^{-1}) & (|u| < u_0), \\ -\mathop{\mathrm{Li}}_2(-z) & (|u| > u_0), \end{cases} \qquad
N_E(u, \theta) := \begin{cases} \mathop{\mathrm{Li}}_3(-z^{-1}) & (|u| < u_0), \\ \mathop{\mathrm{Li}}_3(-z) & (|u| > u_0). \end{cases}
```
Since $`\frac{\partial z}{\partial u} = \zeta'(u) z`$, $`\frac{\partial z}{\partial\theta} = i z`$, and $`\frac{d}{dw}\mathop{\mathrm{Li}}_s(w) = \frac{1}{w}\mathop{\mathrm{Li}}_{s-1}(w)`$ (with $`\mathop{\mathrm{Li}}_1(-w) = -\log(1 + w)`$), **every piece satisfies the exact same differential equations on all three subintervals $`(-L_n, -u_0)`$, $`(-u_0, u_0)`$, and $`(u_0, L_n)`$:**
```math
\frac{\partial L_1}{\partial u} = \begin{cases} -\zeta'\frac{1}{1+z} & (|u| < u_0), \\ +\zeta'\frac{z}{1+z} & (|u| > u_0), \end{cases}
\qquad \frac{\partial M_E}{\partial u} = \zeta'(u)\, L_1(u, \theta), \qquad \frac{\partial N_E}{\partial u} = \zeta'(u)\, M_E(u, \theta),
```
and
```math
\frac{\partial M_E}{\partial \theta} = i\, L_1(u, \theta), \qquad \frac{\partial N_E}{\partial \theta} = i\, M_E(u, \theta).
```
At the jump points $`u = \pm u_0`$, let $`\Delta_{u_0} F := F(u_0^+) - F(u_0^-)`$ and $`\Delta_{-u_0} F := F((-u_0)^+) - F((-u_0)^-)`$ (noting that crossing $`-u_0`$ goes from outside to inside, reversing sign relative to $`+u_0`$!). For any $`\alpha \in (-\pi, \pi)`$, the exact Fourier/Bernoulli inversion formulas for polylogarithms on the unit circle (Jonquière's identities) give:
1. **$`L_1`$ jump:** $`\log(1 + e^{i\alpha}) - \log(1 + e^{-i\alpha}) = \log(e^{i\alpha}) = i\alpha`$, so $`\Delta_{u_0} L_1 = i\alpha_+(\theta)`$ and $`\Delta_{-u_0} L_1 = -i\alpha_-(\theta)`$.
2. **$`M_E`$ jump:** Using $`\mathop{\mathrm{Li}}_2(-e^{i\alpha}) + \mathop{\mathrm{Li}}_2(-e^{-i\alpha}) = 2\sum_{m=1}^{\infty}\frac{(-1)^m\cos(m\alpha)}{m^2} = \frac{\alpha^2}{2} - \frac{\pi^2}{6}`$ on $`[-\pi, \pi]`$,
   ```math
   \Delta_{u_0} M_E = -\mathop{\mathrm{Li}}_2(-e^{i\alpha_+}) - \mathop{\mathrm{Li}}_2(-e^{-i\alpha_+}) = \frac{\pi^2}{6} - \frac{\alpha_+^2}{2}, \qquad \Delta_{-u_0} M_E = -\Bigl(\frac{\pi^2}{6} - \frac{\alpha_-^2}{2}\Bigr).
   ```
3. **$`N_E`$ jump:** Using $`\mathop{\mathrm{Li}}_3(-e^{i\alpha}) - \mathop{\mathrm{Li}}_3(-e^{-i\alpha}) = 2i\sum_{m=1}^{\infty}\frac{(-1)^m\sin(m\alpha)}{m^3} = \frac{i}{6}\alpha(\alpha^2 - \pi^2)`$ on $`[-\pi, \pi]`$,
   ```math
   \Delta_{u_0} N_E = \frac{i}{6}\alpha_+(\alpha_+^2 - \pi^2), \qquad \Delta_{-u_0} N_E = -\frac{i}{6}\alpha_-(\alpha_-^2 - \pi^2).
   ```
*(Note: the outer endpoints $`u = \pm L_n`$ contribute $`|z(\pm L_n)| = \Lambda(r_3/(r_1+r_2))^n < 10^{-300}`$, which are bounded explicitly in the far-tail helpers alongside $`T(u) > 0.05`$.)*

Now integrate by parts on $`(-L_n, -u_0) \cup (-u_0, u_0) \cup (u_0, L_n)`$ using the general piecewise IBP formula $`\int_{-L_n}^{L_n} f'(u) g(u)\,du = [fg]_{-L_n}^{L_n} - (\Delta_{-u_0} f) g(-u_0) - (\Delta_{u_0} f) g(u_0) - \int_{-L_n}^{L_n} f(u) g'(u)\,du`$:

- **Identity 1 (1-step `W_1` identity for $`\Psi_{\mathrm{fin}}'(\theta)`$ and $`\Psi_{\mathrm{fin}}(\theta) - \Psi_{\mathrm{fin}}(0)`$):**
  Differentiating $`\Psi_{\mathrm{fin}}(\theta; u_0) = -\log\Lambda - i\theta + \int_{-L_n}^{L_n} \log(1 + z)\,du`$ gives
  ```math
  \frac{\Psi_{\mathrm{fin}}'(\theta)}{i} = -1 + \int_{-L_n}^{L_n} \frac{z}{1 + z}\,du = (2u_0 - 1) + \int_{-L_n}^{-u_0} \frac{z}{1+z}\,du - \int_{-u_0}^{u_0}\frac{1}{1+z}\,du + \int_{u_0}^{L_n}\frac{z}{1+z}\,du = (2u_0 - 1) + \int_{-L_n}^{L_n} \frac{\partial L_1}{\partial u}\frac{1}{\zeta'(u)}\,du.
  ```
  Applying piecewise IBP with $`f = L_1`$ and $`g = 1/\zeta'`$ (where $`g' = -\zeta''/\zeta'^2 = W_{1,\mathrm{fin}}`$) gives
  ```math
  \frac{\Psi_{\mathrm{fin}}'(\theta)}{i} = (2u_0 - 1) - \frac{i\alpha_+(\theta)}{\zeta'(u_0)} + \frac{i\alpha_-(\theta)}{\zeta'(-u_0)} - \int_{-L_n}^{L_n} L_1(u, \theta)\, W_{1,\mathrm{fin}}(u)\,du.
  ```
  Integrating $`\Psi_{\mathrm{fin}}'(t) = i(\cdots)`$ from $`t = 0`$ to $`\theta`$ and using $`\int_0^\theta i L_1(u, t)\,dt = M_E(u, \theta) - M_E(u, 0)`$ yields **Sub-Lemma G3.2(1)** identically:
  ```math
  \Psi_{\mathrm{fin}}(\theta) - \Psi_{\mathrm{fin}}(0) = i(2u_0 - 1)\theta + \int_0^\theta\Bigl(\frac{\alpha_+(t)}{\zeta'(u_0)} - \frac{\alpha_-(t)}{\zeta'(-u_0)}\Bigr)\,dt - \int_{-L_n}^{L_n}\bigl(M_E(u, \theta) - M_E(u, 0)\bigr)\,W_{1,\mathrm{fin}}(u)\,du.
  ```
- **Identity 2 (2-step `W_2` identity for $`g_{1,\mathrm{fin}}(u_0)`$):**
  Setting $`\theta = 0`$ in Identity 1 and applying piecewise IBP to $`-\int L_1 W_{1,\mathrm{fin}}\,du = -\int \frac{\partial M_E}{\partial u}\bigl(\frac{W_{1,\mathrm{fin}}}{\zeta'}\bigr)\,du`$ with $`g = -\frac{W_{1,\mathrm{fin}}}{\zeta'} = \frac{\zeta''}{\zeta'^3}`$ (so $`-g' = W_{2,\mathrm{fin}}`$) produces the jump term $`-\Delta_{u_0} M_E \cdot \frac{\zeta''(u_0)}{\zeta'(u_0)^3} - \Delta_{-u_0} M_E \cdot \frac{\zeta''(-u_0)}{\zeta'(-u_0)^3} = (\frac{\alpha_+(0)^2}{2} - \frac{\pi^2}{6})(\frac{\zeta''(u_0)}{\zeta'(u_0)^3} - \frac{\zeta''(-u_0)}{\zeta'(-u_0)^3})`$ (using $`\alpha_-(0) = -\alpha_+(0)`$ by conjugation symmetry $`\zeta(-u) = \overline{\zeta(u)}`$!) plus $`+\int_{-L_n}^{L_n} M_E(u, 0)\, W_{2,\mathrm{fin}}(u)\,du`$, proving **Sub-Lemma G3.2(2a)** identically.
- **Identity 3 (2-step `W_2` and 3-step `W_3` identities for $`\Psi_{\mathrm{fin}}''(\theta)`$):**
  Differentiating Identity 1 with respect to $`\theta`$ (using $`\alpha_\pm'(\theta) = 1`$ and $`\frac{\partial L_1}{\partial\theta} = \frac{i}{\zeta'}\frac{\partial L_1}{\partial u}`$) gives
  ```math
  \Psi_{\mathrm{fin}}''(\theta) = \Bigl(\frac{1}{\zeta'(u_0)} - \frac{1}{\zeta'(-u_0)}\Bigr) + \int_{-L_n}^{L_n} \frac{\partial L_1}{\partial u}\Bigl(\frac{W_{1,\mathrm{fin}}}{\zeta'}\Bigr)\,du.
  ```
  Applying piecewise IBP with $`f = L_1`$ and $`g = \frac{W_{1,\mathrm{fin}}}{\zeta'} = -\frac{\zeta''}{\zeta'^3}`$ ($`-g' = -W_{2,\mathrm{fin}}`$) gives **Sub-Lemma G3.2(2b)**:
  ```math
  \Psi_{\mathrm{fin}}''(\theta) = \Bigl(\frac{1}{\zeta'(u_0)} - \frac{1}{\zeta'(-u_0)}\Bigr) + i\Bigl(\frac{\alpha_+(\theta)\zeta''(u_0)}{\zeta'(u_0)^3} - \frac{\alpha_-(\theta)\zeta''(-u_0)}{\zeta'(-u_0)^3}\Bigr) - \int_{-L_n}^{L_n} L_1(u, \theta)\,W_{2,\mathrm{fin}}(u)\,du.
  ```
  Integrating $`-\int \frac{\partial M_E}{\partial u}\bigl(\frac{W_{2,\mathrm{fin}}}{\zeta'}\bigr)\,du`$ by parts one more time (using $`\frac{d}{du}(W_{2,\mathrm{fin}}/\zeta') = W_{3,\mathrm{fin}}`$) immediately gives **Sub-Lemma G3.2(3)**:
  ```math
  \Psi_{\mathrm{fin}}''(\theta) = -H_{\mathrm{fin}0} + B_{1,\mathrm{fin}}(\theta) + B_{2,\mathrm{fin}}(\theta) + \int_{-L_n}^{L_n} M_E(u, \theta)\, W_{3,\mathrm{fin}}(u)\,du.
  ```
- **Identity 4 (Parabola $`\mathop{\mathrm{Li}}_3 / W_2`$ identity in `certify_G3_D_full_iv.py:443-466`):**
  For the parabola model $`\zeta_{\mathrm{par}}(u) = -\tau u^2 + i(\pi + 2\pi u)`$, $`W_{1,\mathrm{par}}/\zeta_{\mathrm{par}}' = -\frac{\zeta_{\mathrm{par}}''}{\zeta_{\mathrm{par}}'^3} = \frac{\tau/4}{(\tau u - i\pi)^3}`$ has derivative $`-W_{2,\mathrm{par}}(u)`$. Integrating $`-\int (M_E(u,\theta) - M_E(u,0)) W_{1,\mathrm{par}}\,du = -\int \frac{\partial}{\partial u}(N_E(u,\theta) - N_E(u,0))\frac{W_{1,\mathrm{par}}}{\zeta_{\mathrm{par}}'}\,du`$ by parts once using the exact $`N_E`$ jump $`\Delta_{\pm u_0} N_E = \pm\frac{i}{6}\alpha_\pm(\alpha_\pm^2 - \pi^2)`$ yields
  ```math
  -\int (M_E(u,\theta) - M_E(u,0))\, W_{1,\mathrm{par}}(u)\,du = \bigl(b_N(\theta) - b_N(0)\bigr) - \int (N_E(u,\theta) - N_E(u,0))\, W_{2,\mathrm{par}}(u)\,du,
  ```
  where $`b_N(\theta) = \frac{-i\tau}{24}\Bigl(\frac{\alpha_+(\theta)(\pi^2 - \alpha_+(\theta)^2)}{(\tau u_0 - i\pi)^3} - \frac{\alpha_-(\theta)(\pi^2 - \alpha_-(\theta)^2)}{(-\tau u_0 - i\pi)^3}\Bigr)`$. This proves the exact identity algebraically (and Part 0 of `certify_G3_D_full_iv.py` independently sanity-checks code transcription to $`< 10^{-8}`$).
- **Identity 5 (Exact harmonicity):** Because $`\Psi_{\mathrm{fin}}(\log\Lambda + i\theta)`$ is holomorphic in $`s = \log\Lambda + i\theta`$, $`\frac{\partial}{\partial(\log\Lambda)}(\frac{1}{i}\frac{\partial\Psi_{\mathrm{fin}}}{\partial\theta}) = -\frac{\partial^2\Psi_{\mathrm{fin}}}{\partial\theta^2}`$. By the chain rule with $`\log\Lambda(u_0) = -\mathop{\mathrm{Re}}\zeta(u_0)`$, taking real parts at $`\theta = 0`$ gives
  ```math
  \frac{d}{du_0} g_{1,\mathrm{fin}}(u_0) = \bigl(-\mathop{\mathrm{Re}}\Psi_{\mathrm{fin}}''(0; u_0)\bigr)\cdot\bigl(-\mathop{\mathrm{Re}}\zeta'(u_0)\bigr).
  ```

### 5.3 Shifted-Line Poisson Identity, Exact $`C_\nu \equiv 0`$, and Box Passage (Sub-Lemmas G3.3–G3.4)
Partitioning $`|w| = \lambda`$ into $`r_0`$ sectors $`\phi = \psi_\nu + \theta/r_0`$ ($`\psi_\nu = \frac{(2\nu + j\bmod 2)\pi}{r_0}`$) and decomposing the $`n`$ roots by $`k \equiv r \pmod{r_0}`$ expresses $`\log F_{\mathrm{pure}}(\lambda e^{i(\psi_\nu + \theta/r_0)}) - \tilde{c}\,\Psi_{\mathrm{fin}}(\theta; u_0)`$ via the Poisson summation formula on spacing $`1/\tilde{c}`$, integrated once by parts:
1. **Proof of $`C_\nu \equiv 0`$:** At $`\lambda = 1`$, $`z(u, \theta)`$ vanishes on the real axis precisely at the two boundary roots $`u = \pm 1/2`$ (where $`1 + e^{\zeta(\pm 1/2) + i\theta} = 1 + e^{i\theta}`$). The Dirichlet midpoint value of the $`1/\tilde{c}`$-periodic Poisson sum at $`u = \pm 1/2`$ equals $`\log(4\sin^2(\theta/2))`$, matching $`\log B^{\mathrm{pure}}(e^{i(\psi_\nu + \theta/r_0)})`$ identically up to the $`k \ne 0`$ harmonics, which decay exponentially to $`0`$ as $`\tilde{c} \to \infty`$ on any fixed sector; hence the additive constant vanishes identically ($`C_\nu \equiv 0`$).
2. **Shifted-line & negative-binomial remainders (`certify_G3_ABC_full_iv.py:135-170`, `certify_G3_D_full_iv.py:229-234`):** Decomposing $`\frac{y_*^\mu}{1 + z} = y_*^\mu - \frac{z y_*^\mu}{1 + z}`$ isolates an exact negative-binomial integral for $`y_*^\mu`$ whose exponent is at least $`\pi^2 c_{\mathrm{re,in}} \tilde{c} / (r_0^2\kappa) \ge 40.15 |D|^3 k^2`$, yielding $`\mathrm{NB\_err} \le 7.32 \times 10^{-18}`$. Shifting each harmonic $`k \ne 0`$ to $`\mathop{\mathrm{Im}} u = \pm Y_{\mathrm{big}} = \pm 0.50\,r_0 \ll y_{\mathrm{branch}} \ge 6.96\,r_0`$ gives $`Y_{\mathrm{big,err}} \le 5.26 \times 10^{-11}`$. Inside $`|\mathop{\mathrm{Im}} u| \le Y_{\mathrm{big}}`$, the pole-enclosure inequality $`\pi D_{\mathrm{hi}} r_0 + 0.25 \tau_{\mathrm{str}}\tau r_0^2 < \frac{r_0 n}{2}\log\frac{1.5}{1 + T_{\mathrm{in}}}`$ proves $`T(x_p) < 0.50`$ for every enclosed pole $`u_p = x_p + i y_p`$, whence the mean-value lower bound $`\frac{\sin^2 b - \sin^2 a}{b^2 - a^2} \ge \mathop{\mathrm{sinc}}(2b)`$ and concavity of $`\log(1+T)`$ on $`[T_{\mathrm{in}}, 0.50]`$ certify $`c_{\mathrm{re,50}} \ge 0.774`$.
3. **Passage from $`(n, c, j, r_0, D)`$ to the G3-A/B/C/D boxes (`make_params` in `certify_G3_D_full_iv.py:601-621`):** On any box $`(\tau \in [\tau_a, \tau_b],\, \tilde{c} \in [\tilde{c}_{\mathrm{lo}}, \tilde{c}_{\mathrm{hi}}])`$ with $`|D| = 1`$:
   - From $`\tau = \tilde{c} r_0 (r_0\kappa) \le 0.45\,\tilde{c}_{\mathrm{hi}} r_0`$, the integer $`r_0`$ satisfies $`r_0 \ge r_{0,\min} := \lceil \tau_a / (0.45\,\tilde{c}_{\mathrm{hi}}) \rceil`$;
   - Hence $`c = r_0 \tilde{c} \ge c_{\min} := \max(r_{0,\min}\tilde{c}_{\mathrm{lo}},\, \tau_a / 0.45)`$, and $`\kappa = \tau / (c r_0) \le \min(0.45/r_{0,\min},\, \tau_b/c_{\min})`$;
   - For the perturbation parameter $`r_0 c \kappa^2`$, $`r_0 = 1 \implies r_0 c\kappa^2 = c\kappa^2 < 42`$ while $`r_0 \ge 2 \implies r_0 c\kappa^2 = (r_0^3 c\kappa^2)/r_0^2 \le 60/4 = 15 < 42`$, and $`r_0 c\kappa^2 = \tau(r_0\kappa) = \tau^2/(\tilde{c} r_0^2) = \tilde{c}(r_0\kappa)^2`$, yielding the exact uniform box ceiling
     ```math
     r_0 c \kappa^2 \le \min\Bigl(42,\; 0.45\,\tau_b,\; \frac{\tau_b^2}{\tilde{c}_{\mathrm{lo}} r_{0,\min}^2},\; 0.2025\,\tilde{c}_{\mathrm{hi}}\Bigr).
     ```
   - Together with Pigeonhole-Annulus Lemma R2.1(5) (`certify_G3_D_full_iv.py:206-227`, certifying $`E_{\mathrm{cubic,G3}} \le 2.80 \times 10^{-6}`$ for every $`\lambda_* \in [0.05, 3.00]`$, verified on every box), the five sub-cases A1, A2, B, C, and D (37 seamless $`\tau`$-slices across `[1.05, 40.0]`) partition Box G3 without crevices and certify $`I_{\mathrm{full}}(\tilde{\lambda})/L^1(\tilde{\lambda}) \ge +0.0545 > 0`$.
