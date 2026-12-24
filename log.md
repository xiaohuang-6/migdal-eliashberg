# Verification Log — PC-003038

- Deterministically compressed 8 source artifacts (`problem.json`, `solve.py`, `results_0.json`–`results_5.json`) into `data/` using `gzip -9 -n` (`mtime=0`) and recorded uncompressed/compressed byte counts and SHA-256 digests in `data/manifest.json`.
- Omitted internal batch-scheduler scripts and transient job state files.
- Derived exact rational second-order ($s_1, s_2$) and fourth-order ($c_4^{\mathrm{NC}}, c_4^{\mathrm{X}}, c_4^{\mathrm{tot}}$) Rayleigh–Schrödinger coefficients for the $L=6$, $K=0$ 1D Holstein ring in the Lee–Low–Pines frame, verified the atomic-limit cancellation $c_4^{\mathrm{NC}} + c_4^{\mathrm{X}} = 0$, and matched $c_4^{\mathrm{tot}}$ against the archived exact-diagonalization data at small $\lambda$.
- Built pure-stdlib verifier `verify.py` checking all manifest digests, all 768 dataset records (coupling, $E_2$, $Z_2$, local phonon probability normalization, $0 < Z \le P(n_0=0)$, operator lower bound $E \ge -2-2\lambda$, strict monotonicity in $\lambda$, variational ordering $E_6 < E_5 < E_4$, breakdown/basis-convergence thresholds, and fourth-order Richardson extrapolation), plus 12/12 fail-closed tamper tests.
- Verified byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh` and confirmed zero private paths or internal identifiers.
