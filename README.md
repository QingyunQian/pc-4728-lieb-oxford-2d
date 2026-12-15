# Rigorous Universal, Uniform-Gas, and Exchange-Only Lieb–Oxford Bounds in Two Dimensions (`PC-4728`)

This repository contains the complete mathematical proof, exact-rational certificates, and standalone pure-Python-standard-library verifier for **rigorous partial progress on Physics Commons problem `PC-4728`** (*Optimal universal Lieb–Oxford constants in two and three spatial dimensions*).

## Main Certified Results

| Result | Quantity | Previous Best Rigorous Bound | Our Certified Bound | Verification Method |
| :--- | :--- | :--- | :--- | :--- |
| **Theorem 1** | Universal 2D Lieb–Oxford constant $C_2$ (pure-local, $1/r$ Coulomb) | $C_2 \le 192\sqrt{2\pi} \approx 481.275$ (Lieb–Solovej–Yngvason, PRB 1995) | **$C_2 \le 2.13838132$** ($225.06\times$ improvement; closes $99.963\%$ of $[1.960516, 481.275]$) | Pure-stdlib 160-bit exact dyadic-rational interval arithmetic on all of $(0, \infty)^2$ (`92,682` boxes, `max_depth=6`) |
| **Theorem 2A** | 2D uniform electron gas (jellium) $-c_{\mathrm{UEG}}(1, 2)$ | $2\sqrt{\pi} - \frac{8}{3\sqrt{\pi}} \approx 2.040402$ (2D uniform ion disk) | **$-c_{\mathrm{UEG}}(1, 2) \le 6\sqrt{\frac{6\pi}{175}} \le 1.96916809$** | Closed-form elementary proof (uniform 3D ball) |
| **Theorem 2B** | 2D uniform electron gas (jellium) $-c_{\mathrm{UEG}}(1, 2)$ | $2\sqrt{\pi} - \frac{8}{3\sqrt{\pi}} \approx 2.040402$ | **$-c_{\mathrm{UEG}}(1, 2) \le \sqrt{\frac{259\,977\,800\,\pi}{210\,729\,057}} \le 1.96870597$** (within $0.418\%$ of 2D triangular Wigner crystal $1.96051579$) | Closed-form elementary proof (parabolic 3D smearing $\mu_{2/5}$) |
| **Theorem 3A** | 2D exchange-only constant $C_{2,\mathrm{x}}$ (Slater determinants / $0 \le \gamma_1 \le 1$) | Inherited from $C_2 \le 481.275$ | **$C_{2,\mathrm{x}} \le \frac{\sqrt{10\pi}}{3} \le 1.86833041 < 1.96051579 \le C_2$** | Pure-algebra closed-form + exact 64-term nonnegative Bernstein identity |
| **Theorem 3B** | 2D exchange-only constant $C_{2,\mathrm{x}}$ (density-matrix-weighted) | Inherited from $C_2 \le 481.275$ | **$C_{2,\mathrm{x}} \le 1.70759623$** (within $2.21\%$ of 2D 1-electron Lane–Emden limit $C_{2,1} \approx 1.670719$) | Pure-stdlib 160-bit exact dyadic-rational interval arithmetic on all of $(0, \infty)^2$ (`24,034` boxes, `max_depth=5`) |

*Scope note:* Exact optimal values of $C_2$ and $C_3$ remain open. In 3D, the current frontier is $1.44423 \le C_3 < 1.4508$ (Gunnar K. Pálsson, `arXiv:2612.12980`, Dec 2026) and $C_{3,\mathrm{x}} \le 1.0935$ (Ye Li, `arXiv:2612.19596`, Dec 2026).

## Reproducing the Exact Verification

Zero external dependencies are required (`numpy`, `scipy`, `mpmath`, and IEEE floating-point arithmetic are **not** used in any verification path). Run the standalone pure-standard-library verifier (completes in ~5.6 minutes on a single CPU core):

```bash
python3 -IS verify_all.py
```

## Repository Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof of Theorems 1, 2, 3A, and 3B, including $L^1 \cap L^{3/2}$ regularity, unconditional $L^{5/4}$ Fubini justification, exact 3D-ball pair electrostatics, the 2D Legendre–exponential Bessel PSD kernel, and the 5-region exact dyadic certification lemmas.
- [`verify_all.py`](verify_all.py): Self-contained pure-Python-stdlib (`fractions`, `json`, `math`, `os`, `sys`, `time` only) exact dyadic-rational interval verifier (`S = 160`, Machin's $\pi$ enclosure) replaying all four theorems.
- `certs/`: Exact rational JSON certificates for Theorem 1 (`cert_c2.json`) and Theorem 3B (`cert_c2x.json`).
- [`verification_output.txt`](verification_output.txt): Verbatim stdout from `python3 -IS verify_all.py`.
- [`log.md`](log.md): Chronological discovery, failed-approach audit, and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Privacy-audited, redacted AI session trajectory.

## License

Text and data are licensed under CC BY 4.0; code is licensed under Apache-2.0.
