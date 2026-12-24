# Exact Fourth-Order Vertex-Correction Decomposition and Finite-Basis Audit of the $L=6$ Single-Carrier Holstein Ring

**Problem:** `PC-003038` (*Validity and breakdown mechanism of Migdal-Eliashberg theory at strong electron-phonon coupling in real crystals*)  
**Submission type:** Partial result (exact rational perturbation-theory decomposition + controlled single-carrier model audit)

---

## 1. Scope and Relationship to `PC-003038`

Problem `PC-003038` asks whether standard first-principles DFT-based Migdal–Eliashberg (ME) predictions in a dynamically stable real crystal break down before structural instability as the dimensionless electron–phonon coupling $\lambda$ increases, and by what mechanism (Pickett, *Rev. Mod. Phys.* 95, 021001 (2023), [arXiv:2204.05930](https://arxiv.org/abs/2204.05930); Mishra, Mori, and Margine, *npj Comput. Mater.* 11, 342 (2025), [arXiv:2507.01897](https://arxiv.org/abs/2507.01897)).

This package does **not** claim to resolve the real-crystal many-electron problem and is presented strictly as a **model-level aside** on the **zero-total-momentum ($K=0$) single-carrier 1D Holstein ring** in the Lee–Low–Pines (electron-centered) frame for $L = 6$ sites, hopping $t = 1$ (free half-bandwidth $2t = 2$), two phonon frequencies $\omega \in \{0.5, 1.5\}$ ($\omega/2t \in \{0.25, 0.75\}$), three local phonon cutoffs $m \in \{4, 5, 6\}$ ($n_r \in \{0, \dots, m-1\}$, Hilbert-space dimensions $D = m^L \in \{4096, 15625, 46656\}$), and $128$ evenly spaced couplings $\lambda \in [0.05, 3.0]$ with $g = \sqrt{2\lambda\omega}$.

**Important cutoff-convergence restriction ($\lambda \gtrsim 1$ withdrawn from physical interpretation):** For strong coupling $\lambda \gtrsim 1$ (in particular $\lambda = 3, \omega = 0.5$), the truncated local phonon cutoffs $m \le 6$ are **not converged** (the ground-state energy still shifts by $\sim 0.25\text{--}0.29$ per added local phonon state from $m = 4$ to $m = 6$, and beyond). Accordingly, **all physical interpretations for $\lambda \gtrsim 1$ are withdrawn**; the exact diagonalization archive is retained strictly as a finite-basis audit at fixed $m \le 6$, and any departure of $E$ and $Z$ from weak-coupling second-order perturbation theory at $\lambda \ll 1$ reflects **failure of low-order perturbation theory**, *not* a breakdown of Migdal–Eliashberg theory in real crystals.

Real-crystal ingredients **absent** from this diagnostic include: electronic Coulomb repulsion, finite carrier density and pairing/Cooper channels, dispersive anharmonic phonon branches, phonon softening toward a charge-density-wave or structural instability, and momentum-dependent electron–phonon matrix elements. In the broader literature on Holstein lattice models, DQMC studies (Esterlis et al., [arXiv:1711.01493](https://arxiv.org/abs/1711.01493)) and analytical studies (Yuzbashyan and Altshuler, [arXiv:2206.01593](https://arxiv.org/abs/2206.01593)) show that ME breakdown is closely tied to polaron/bipolaron formation and loss of quasiparticle coherence at strong coupling.

---

## 2. Hamiltonian and Observables in the Lee–Low–Pines Frame

Starting from the 1D Holstein Hamiltonian with periodic boundary conditions on $L$ sites,
$$
H = -t \sum_{r=0}^{L-1} (c_{r+1}^\dagger c_r + c_r^\dagger c_{r+1}) + \omega \sum_{r=0}^{L-1} b_r^\dagger b_r + g \sum_{r=0}^{L-1} c_r^\dagger c_r (b_r + b_r^\dagger),
$$
with $t = 1$, applying the Lee–Low–Pines canonical transformation $U = \exp\!\left(i \hat{x}_e \sum_q q b_q^\dagger b_q\right)$ eliminates the electron coordinate and yields, in the $K = 0$ total-momentum sector:
$$
H_{\mathrm{LLP}}(0) = \omega \sum_{r=0}^{L-1} b_r^\dagger b_r - (T + T^\dagger) + g (b_0 + b_0^\dagger),
$$
where $T$ is the cyclic lattice shift operator acting on phonon occupation configurations $|n_0, n_1, \dots, n_{L-1}\rangle \mapsto |n_1, \dots, n_{L-1}, n_0\rangle$.

The solver encodes basis states as base-$m$ integers $x = \sum_{i=0}^{L-1} n_i m^i \in \{0, \dots, m^L - 1\}$, so $a = x \bmod m = n_0$ and the cyclic shift maps $x \mapsto \lfloor x/m \rfloor + m^{L-1} a$. The computed ground-state observables are:

- Ground-state energy $E = E_0(\lambda, \omega; L, m)$,
- Quasiparticle residue $Z = |\langle 0 | \Psi_0 \rangle|^2 = P(n_0 = n_1 = \dots = n_{L-1} = 0)$,
- Local phonon occupation distribution on the electron's site, $P(n_0 = n) = \sum_{x :\, x \bmod m = n} |\langle x | \Psi_0 \rangle|^2$ for $n = 0, \dots, m-1$.

### Exact Structural Inequalities

For every parameter tuple $(L, m, \omega, \lambda)$:

1. **Normalization and non-negativity:** $P(n_0 = n) \ge 0$ and $\sum_{n=0}^{m-1} P(n_0 = n) = 1$.
2. **Residue upper bound:** Because the zero-phonon vacuum $|0,\dots,0\rangle$ is a subset of states with $n_0 = 0$,
   $$
   0 < Z \le P(n_0 = 0) \le 1.
   $$
3. **Operator lower bound:** Since $-(T + T^\dagger) \ge -2$ and completing the square on the local oscillator gives
   $$
   \omega b_0^\dagger b_0 + g(b_0 + b_0^\dagger) = \omega \left(b_0 + \frac{g}{\omega}\right)^\dagger\!\left(b_0 + \frac{g}{\omega}\right) - \frac{g^2}{\omega} \ge -\frac{g^2}{\omega} = -2\lambda,
   $$
   and $\omega b_r^\dagger b_r \ge 0$ for $r \ge 1$, the exact ground-state energy obeys
   $$
   E \ge -2 - 2\lambda
   $$
   for every $m$ (truncating the Hilbert space can only raise $E$).
4. **Variational basis ordering:** Because the truncated space for $m$ is a proper subspace of that for $m+1$, the Rayleigh–Ritz principle requires
   $$
   E(m=6) \le E(m=5) \le E(m=4).
   $$
   In the archived dataset, strict inequality holds at every coupling point ($\max(E_5 - E_4) = -2.333\times 10^{-7}$, $\max(E_6 - E_5) = -2.458\times 10^{-9}$).

---

## 3. Exact Second- and Fourth-Order Rational Perturbation Theory ($L=6$)

In momentum space, the free electron dispersion is $\varepsilon(q) = -2\cos q$ for $q = 2\pi k/L$ ($k = 0, \dots, L-1$), so the single-phonon excitation denominator is
$$
\Delta_q = \omega + \varepsilon(q) - \varepsilon(0) = \omega + 2 - 2\cos q.
$$
For $L = 6$, the kinetic excitation energies $e_k = 2 - 2\cos(2\pi k/6)$ are exact integers:
$$
(e_0, e_1, e_2, e_3, e_4, e_5) = (0, 1, 3, 4, 3, 1).
$$
Consequently, for rational $\omega$, the momentum sums
$$
s_1(\omega) = \frac{1}{L}\sum_{q} \frac{1}{\Delta_q}, \qquad s_2(\omega) = \frac{1}{L}\sum_{q} \frac{1}{\Delta_q^2}
$$
are exact rational numbers.

### 3.1 Second-Order (On-Shell One-Loop / Non-Crossing) Baseline

The one-loop phonon-emission self-energy is $\Sigma^{(1)}(0, E) = (g^2/L)\sum_q (E - \varepsilon(q) - \omega)^{-1}$. Evaluating on shell at $E = \varepsilon(0) = -2$ yields
$$
E_2(\lambda) = -2 - g^2 s_1(\omega) = -2 - 2\lambda\omega s_1(\omega),
$$
and the corresponding quasiparticle residue is
$$
Z_2(\lambda) = \left[1 - \left.\frac{\partial \Sigma^{(1)}(0, E)}{\partial E}\right|_{E=-2}\right]^{-1} = \frac{1}{1 + g^2 s_2(\omega)} = \frac{1}{1 + 2\lambda\omega s_2(\omega)}.
$$

### 3.2 Exact Fourth-Order Decomposition: Non-Crossing vs. Crossed (Vertex) Diagrams

By standard fourth-order Rayleigh–Schrödinger perturbation theory for $H = H_0 + gV$ with $\langle 0 | V | 0 \rangle = 0$,
$$
E^{(4)} = -\sum_{n,p,l \neq 0} \frac{V_{0n} V_{np} V_{pl} V_{l0}}{\Delta_n \Delta_p \Delta_l} - E^{(2)} \sum_{n \neq 0} \frac{|V_{0n}|^2}{\Delta_n^2}.
$$
Here $n, l$ are one-phonon states $|q_1\rangle, |q_2\rangle$ and $p$ is a two-phonon state $|q_1, q_2\rangle$ with energy denominator $\Delta_{q_1, q_2} = 2\omega + e_{(q_1+q_2)\bmod L}$. Separating the two Wick contractions yields the exact decomposition
$$
E^{(4)} = \left(c_4^{\mathrm{NC}} + c_4^{\mathrm{X}}\right)\lambda^2,
$$
with ($g^4 = 4\omega^2\lambda^2$):
- **Non-crossing (self-consistent Born / Migdal rainbow) coefficient:**
  $$
  c_4^{\mathrm{NC}} = 4\omega^2 \left( s_1 s_2 - \frac{1}{L^2}\sum_{q_1,q_2} \frac{1}{\Delta_{q_1}^2 \Delta_{q_1,q_2}} \right),
  $$
  where $+4\omega^2 s_1 s_2$ is the on-shell renormalization term $-E^{(2)} g^2 s_2$.
- **Crossed (one-vertex-correction) coefficient:**
  $$
  c_4^{\mathrm{X}} = -4\omega^2 \cdot \frac{1}{L^2}\sum_{q_1,q_2} \frac{1}{\Delta_{q_1} \Delta_{q_1,q_2} \Delta_{q_2}}.
  $$
For $q_1 = q_2$, the bosonic factor $(\sqrt{2})^2 = 2$ automatically supplies both the uncrossed and crossed contributions within the unrestricted double sum over $(q_1, q_2)$.

### 3.3 Atomic-Limit Check ($t = 0$)

When $t = 0$, all excitation denominators flatten to $\Delta_q = \omega$ and $\Delta_{q_1,q_2} = 2\omega$, giving $s_1 s_2 = \omega^{-3}$ and both double sums equal to $(2\omega^3)^{-1}$. Thus:
$$
c_4^{\mathrm{NC}} = +\frac{2}{\omega}, \qquad c_4^{\mathrm{X}} = -\frac{2}{\omega}, \qquad c_4^{\mathrm{NC}} + c_4^{\mathrm{X}} = 0.
$$
This matches the exact Lang–Firsov energy $E_{\mathrm{LF}} = -g^2/\omega = -2\lambda$, which terminates identically at order $O(\lambda)$.

### 3.4 Exact Rational Values for $L = 6$ and Comparison to Exact Diagonalization

| Parameter | $s_1$ | $s_2$ | $c_4^{\mathrm{NC}}$ (rainbow) | $c_4^{\mathrm{X}}$ (vertex) | $c_4^{\mathrm{tot}}$ | Extrap. $(E_6 - E_2)/\lambda^2$ | Abs. diff |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\omega = 1/2$ | $130/189$ | $10124/11907$ | $+2275369/11252115$ ($+0.20221701$) | $-47573/178605$ ($-0.26635872$) | $-144346/2250423$ ($-0.06414172$) | $-0.06410464$ | $3.71\times 10^{-5}$ |
| $\omega = 3/2$ | $518/1485$ | $109804/735075$ | $+149031479/849011625$ ($+0.17553526$) | $-142529/571725$ ($-0.24929643$) | $-8946298/121287375$ ($-0.07376116$) | $-0.07375177$ | $9.40\times 10^{-6}$ |

**Physical conclusion (exact at $O(\lambda^2)$):** At both phonon frequencies, the non-crossing (Migdal-rainbow) fourth-order term $c_4^{\mathrm{NC}}$ is **positive** (suppressing polaron binding relative to $E_2$), whereas the crossed vertex correction $c_4^{\mathrm{X}}$ is **negative** and strictly larger in magnitude ($|c_4^{\mathrm{X}}| / c_4^{\mathrm{NC}} \approx 1.32$ at $\omega = 0.5$ and $1.42$ at $\omega = 1.5$). The vertex correction therefore **reverses the sign** of the net $O(\lambda^2)$ energy shift and drives the true energy strictly below $E_2$ at weak coupling.

---

## 4. Dataset Audit Across All 768 Records

All 8 source files (`problem.json`, `solve.py`, `results_0.json`–`results_5.json`) are archived with deterministic `gzip -9 -n` (`mtime=0`) and verified against SHA-256 digests in `data/manifest.json`. Checking all $6 \times 128 = 768$ parameter rows yields:

- $\max |g - \sqrt{2\lambda\omega}| = 0.00$,
- $\max |E_2 - (-2 - g^2 s_1)| = 0.00$,
- $\max |Z_2 - (1 + g^2 s_2)^{-1}| = 0.00$,
- $\max \left|\sum_{n=0}^{m-1} P(n_0 = n) - 1\right| = 1.69\times 10^{-14}$,
- $0 < Z \le P(n_0 = 0)$ satisfied on all $768/768$ rows,
- Strict monotonicity of both $E(\lambda)$ and $Z(\lambda)$ (decreasing with $\lambda$) on all $6$ curves,
- Operator lower bound $E \ge -2 - 2\lambda$ satisfied on all $768/768$ rows (minimum gap $0.047491$),
- Strict variational ordering $E(m=6) < E(m=5) < E(m=4)$ at every coupling point for both frequencies.

---

## 5. Breakdown Thresholds and Finite-Basis Truncation Diagnostic

### 5.1 Departure from Second-Order Theory ($m = 6$)

| Threshold | $\omega = 0.5$ | $\omega = 1.5$ |
|---|---:|---:|
| $|Z_6 - Z_2| > 0.01$ | $\lambda = 0.1661$ ($j=5$) | $\lambda = 0.2591$ ($j=9$) |
| $|E_6 - E_2| > 0.01$ | $\lambda = 0.3752$ ($j=14$) | $\lambda = 0.3752$ ($j=14$) |
| $|Z_6 - Z_2| > 0.10$ | $\lambda = 0.6075$ ($j=24$) | $\lambda = 0.9327$ ($j=38$) |
| $|E_6 - E_2| > 0.10$ | $\lambda = 1.0488$ ($j=43$) | $\lambda = 1.0720$ ($j=44$) |
| $|E_6 - E_5| > 0.01$ (basis diff) | $\lambda = 0.9094$ ($j=37$) | $\lambda = 1.1417$ ($j=47$) |
| $P_6(n_0 = 5) > 0.01$ (cutoff tail) | $\lambda = 1.2346$ ($j=51$) | $\lambda = 1.9780$ ($j=83$) |

The quasiparticle residue $Z$ deviates from second-order perturbation theory well before the ground-state energy $E$, and earlier in the more adiabatic regime ($\omega = 0.5$ vs. $\omega = 1.5$).

### 5.2 Strong-Coupling Endpoint ($\lambda = 3.0$, $j = 127$)

| $\omega$ | $\alpha_{\mathrm{LF}} = 2\lambda/\omega$ | $E_4$ | $E_5$ | $E_6$ | $E_2$ | $Z_4$ | $Z_5$ | $Z_6$ | $Z_2$ | $P_4(3)$ | $P_5(4)$ | $P_6(5)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.5$ | $12$ | $-4.047974$ | $-4.338759$ | $-4.604255$ | $-4.063492$ | $0.156904$ | $0.087510$ | $0.045191$ | $0.281629$ | $0.089633$ | $0.069303$ | $0.060081$ |
| $1.5$ | $4$ | $-5.248071$ | $-5.600064$ | $-5.847340$ | $-5.139394$ | $0.285427$ | $0.190355$ | $0.131085$ | $0.426548$ | $0.070955$ | $0.044785$ | $0.028646$ |

At $\omega = 0.5, \lambda = 3.0$, the Lang–Firsov coherent-state parameter is $\alpha_{\mathrm{LF}} = 2\lambda/\omega = 12$, so truncating at $m = 6$ ($n_0 \le 5$) retains significant weight at the cutoff boundary ($P_6(5) = 0.0601$) and shifts $E_6 - E_5 = -0.2655$. Notably, at $m = 4$ the artificial cutoff raises $E_4 = -4.0480$ *above* $E_2 = -4.0635$, illustrating why cutoff-occupancy monitoring across multiple $m$ is essential before interpreting strong-coupling slopes as converged polaron physics.

---

## 6. Verification

Run:
```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```
The verifier uses only the Python 3 standard library, checks manifest SHA-256 digests, all 768 dataset rows, exact rational $s_1, s_2, c_4^{\mathrm{NC}}, c_4^{\mathrm{X}}, c_4^{\mathrm{tot}}$ identities and atomic-limit cancellation, and executes 12/12 fail-closed tamper tests.

---

## 7. References

1. Warren E. Pickett, *Room Temperature Superconductivity: the Roles of Theory and Materials Design*, Rev. Mod. Phys. **95**, 021001 (2023), https://arxiv.org/abs/2204.05930.
2. Shashi B. Mishra, Hitoshi Mori, and Elena R. Margine, *Electron-phonon vertex correction effect in superconducting $\mathrm{H}_3\mathrm{S}$*, npj Comput. Mater. **11**, 342 (2025), https://arxiv.org/abs/2507.01897.
3. Ilya Esterlis, Benjamin Nosarzewski, Edwin W. Huang, Brian Moritz, Thomas P. Devereaux, Douglas J. Scalapino, and Steven A. Kivelson, *Breakdown of Migdal-Eliashberg theory; a determinant quantum Monte Carlo study*, https://arxiv.org/abs/1711.01493.
4. Emil A. Yuzbashyan and Boris L. Altshuler, *Breakdown of the Migdal-Eliashberg theory and a theory of lattice-fermionic superfluidity*, https://arxiv.org/abs/2206.01593.
