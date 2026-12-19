# PC-4674: Uniform-in-m Integrated Local Energy and Pointwise Decay for the Linear Scalar Wave Equation on Extremal Kerr

This repository contains a self-contained mathematical proof, Lean 4.35.0 companion formalization, and pure standard-library Python symbolic verifier resolving OpenRSI Physics Commons problem **PC-4674** (*Uniform-in-m integrated energy and decay estimates for unbounded azimuthal modes of the linear wave equation on extremal Kerr*, posed in D. Gajic, `arXiv:2302.06636v2` §1.4 & §6 and restated in `arXiv:2603.28874` §1.3).

## Main Result and Scope

In units $M = a = 1$ with horizon angular velocity $\Omega_H = 1/2$, regular horizon-penetrating coordinates $v_0 = t + 2\log x - 2/x$ ($x = r - 1$), $\phi_0 = \phi - 1/x$, and radiation time $\tau = t + h(x)$, let $D$ denote the weighted Sobolev norm of smooth, rapidly decaying initial data with at most $640$ spatial derivatives (including azimuthal derivatives) and weight $(1+x)^{20}$ on the standard horizon-penetrating slice $v_0 = 0$ (or weight $(1+x)^{640}$ on general regular asymptotically flat horizon-penetrating slices described in §8). Then for the full sum over all azimuthal modes $m \in \mathbb{Z}$, with constants completely independent of $m$:

1. **Integrated local energy up to the horizon and first derivatives on compact exterior annuli**: For every $0 < a_0 < b_0 < \infty$,
   $$\int_0^\infty \left(\int_{0 < x < b_0} |\psi|^2\,d\mu + \int_{a_0 < x < b_0} \bigl(|\partial_{v_0}\psi|^2 + |\partial_x\psi|^2 + |\nabla_{\mathbb{S}^2}\psi|^2\bigr)\,d\mu\right) dv_0 \le C_{a_0, b_0} D^2.$$
2. **Uniform pointwise field decay up to and including the future horizon**:
   $$(1+x)|\psi| \le C D (1 + |\tau|)^{-1/1000}, \qquad v_0 \ge 0,$$
   which also yields $(1+x)^{1-1/1000}|\psi| \lesssim D(1+v_0)^{-1/1000}$ across the entire future exterior and on the future event horizon by continuity.

**Scope boundaries stated transparently**:
- The slice-transfer theorem in §8 covers regular horizon-penetrating Cauchy slices that are uniformly regular asymptotically flat graphs on the exterior end; arbitrary asymptotically null (hyperboloidal) slices are outside that argument.
- No optimal decay exponent, sharp late-time tail coefficient, or bound on nondegenerate transversal derivatives at the extremal horizon (Aretakis instability) is claimed.
- The proof shares the rotated log-radius contour method with concurrent submission `#2643` (`PC-5850`, qualitative exterior decay at fixed points) and establishes the full quantitative, all-$m$ summable barrier/Wronskian, radial-measure Green kernel, frequency-variation, and horizon-penetrating estimates independently from first principles.

## Verification Artifacts

- `PROOF.md`: Complete self-contained mathematical proof (§§1–8).
- `PC4674.lean`: Lean 4.35.0 / Mathlib formalization of 8 supporting radial flux, mode-exclusion, unit-current amplitude, and barrier-growth theorems (`potential_identity`, `potential_lower_bound`, `flux_derivative`, `zero_of_flux_limits`, `mode_exclusion`, `amplitude_equation`, `core_lower_bound`, `barrier_derivative`) compiled with `-DwarningAsError=true` and only standard axioms `[propext, Classical.choice, Quot.sound]`. Note that `PC4674.lean` formalizes these supporting ODE/flux/barrier reductions rather than a `Challenge.lean`/`Solution.lean` comparator interface; the full PDE theorem rests on `PROOF.md`.
- `verify_pc4674.py`: Pure Python 3 standard-library exact rational Laurent-polynomial verifier checking coordinate separation, horizon-regular operator cancellations, outgoing amplitude equations, rotated contour imaginary-part identities, flux differentiation, unit-current amplitude numerators, phase derivatives, and the derivative/rate loss budget.
- `outputs/verification_output.txt`: Recorded output of `sh check_lean.sh` and `python3 -I -B verify_pc4674.py`.
- `trace/session_trace.jsonl` & `AI_TRAJECTORY.md`: Chronological redacted session record in UTC.
- `SHA256SUMS.txt`: SHA-256 manifest covering all files in the repository.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc4674.py
shasum -a 256 -c SHA256SUMS.txt
```
