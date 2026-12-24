# PC-003038 — Single-Carrier Holstein Polaron Diagnostic and Vertex-Correction Breakdown of Second-Order / Non-Crossing Theory

This repository contains a clean, reproducible, **partial-result** package for Physics Commons problem **PC-3038** (`PC-003038`: *Validity and breakdown mechanism of Migdal-Eliashberg theory at strong electron-phonon coupling in real crystals*).

> **Scope note:** This submission does **not** solve the real-crystal first-principles DFT + Migdal–Eliashberg problem posed in `PC-003038`. It analyzes a controlled, single-carrier 1D Holstein ring benchmark ($L = 6$, total momentum $K = 0$, Lee–Low–Pines frame) comparing exact sparse diagonalization at three local phonon cutoffs ($m \in \{4, 5, 6\}$) and two phonon frequencies ($\omega \in \{0.5, 1.5\}$ in units of hopping $t = 1$) against weak-coupling second-order / non-crossing (Migdal-rainbow) perturbation theory and the exact rational fourth-order vertex-correction decomposition. Crystal-specific anharmonicity, phonon softening, structural instability, and many-electron pairing are omitted.

## Key Verified Results

1. **Exact second- and fourth-order rational decomposition on the $L=6$ ring ($t=1$):**
   Because $\cos(2\pi k/6) \in \{1, 1/2, -1/2, -1\}$ are rational, the single-phonon energy denominators $\Delta_q = \omega + 2 - 2\cos q$ and all second- and fourth-order Rayleigh–Schrödinger coefficients are exact rational numbers (`fractions.Fraction`):
   - At $\omega = 1/2$:
     - $s_1 = 130/189$, $s_2 = 10124/11907$,
     - $c_4^{\mathrm{NC}}$ (non-crossing / Migdal-rainbow) $= +2275369/11252115 \approx +0.20221701$,
     - $c_4^{\mathrm{X}}$ (crossed / one-vertex) $= -47573/178605 \approx -0.26635872$,
     - $c_4^{\mathrm{tot}} = -144346/2250423 \approx -0.06414172$.
   - At $\omega = 3/2$:
     - $s_1 = 518/1485$, $s_2 = 109804/735075$,
     - $c_4^{\mathrm{NC}} = +149031479/849011625 \approx +0.17553526$,
     - $c_4^{\mathrm{X}} = -142529/571725 \approx -0.24929643$,
     - $c_4^{\mathrm{tot}} = -8946298/121287375 \approx -0.07376116$.
   - In the atomic (Lang–Firsov) limit $t \to 0$, $c_4^{\mathrm{NC}} = +g^4/(2\omega^3)$ and $c_4^{\mathrm{X}} = -g^4/(2\omega^3)$ cancel identically, reproducing the exact termination $E_{\mathrm{LF}} = -g^2/\omega = -2\lambda$.
   - On the $L=6$ ring, linear extrapolation of $(E_6 - E_2)/\lambda^2$ from the lowest two couplings ($\lambda = 0.05, 0.07323$) matches $c_4^{\mathrm{tot}}$ to $3.71\times 10^{-5}$ ($\omega = 0.5$) and $9.40\times 10^{-6}$ ($\omega = 1.5$), confirming that the **crossed vertex diagram reverses the sign** of the $O(\lambda^2)$ energy shift relative to the non-crossing approximation.

2. **Exact 768-row dataset audit (`results_0.json.gz`–`results_5.json.gz`):**
   - Verified SHA-256 digests and sizes for all 8 deterministically compressed files in `data/manifest.json`.
   - Checked all 768 records ($6$ files $\times$ $128$ couplings $\lambda \in [0.05, 3.0]$): exact agreement of $g = \sqrt{2\lambda\omega}$, $E_2$, $Z_2$ (max error $0.00$), local phonon normalization $\sum_n P(n_0=n) = 1$ (max error $1.69\times 10^{-14}$), exact inequality $0 < Z \le P(n_0=0) \le 1$, operator lower bound $E \ge -2 - 2\lambda$, strict monotonicity in $\lambda$, and variational basis ordering $E(m=6) < E(m=5) < E(m=4)$ at every coupling.

3. **Weak-coupling breakdown vs. finite-basis truncation diagnostic:**
   - The quasiparticle residue $Z$ breaks away from $Z_2$ significantly earlier than $E$ breaks away from $E_2$ (e.g. $|Z_6 - Z_2| > 0.01$ at $\lambda = 0.1661$ for $\omega = 0.5$ and $\lambda = 0.2591$ for $\omega = 1.5$, versus $|E_6 - E_2| > 0.01$ at $\lambda = 0.3752$ for both frequencies).
   - At strong coupling ($\lambda = 3.0$), local phonon cutoff occupancy $P_6(n_0 = 5)$ reaches $0.06008$ ($\omega = 0.5$, where Lang–Firsov $\alpha = 2\lambda/\omega = 12$) and $0.02865$ ($\omega = 1.5$, where $\alpha = 4$), quantitatively showing where the $m=6$ truncated Hilbert space ($D = 46{,}656$) loses convergence in the small-polaron tail.

## Repository Contents

- `proof.md` — full mathematical derivation, exact rational tables, breakdown & convergence audit, honest scope limits, and verified references.
- `verify.py` / `verify.sh` — self-contained pure-stdlib Python 3 verifier (zero external dependencies) with 12/12 fail-closed tamper tests.
- `check_output.txt` — deterministic stdout captured from `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`.
- `candidate.json` — machine-readable summary of verified results and checksums.
- `log.md` — concise verification log.
- `data/` — losslessly compressed (`gzip -9 -n`, `mtime=0`) source artifacts and `data/manifest.json`.

## Reproducing Verification

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```
