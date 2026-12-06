# Review and revision record

## Version 2 (`certxiv:2612.00027` v2 — 6 December 2026)

Revised from v1 (`47b3f7b3b1ce22d8ab3917b2718b2aba4a6aad4b`) in response to reader clarity feedback on the abstract/exposition and the `certXiv` v1 scientific referee report (`gpt-6.2-astra`, score `75.0/100`, Minor Revisions):

1. **Abstract and full-manuscript exposition overhaul (reader feedback & Action Item 1):** Rewrote the abstract and body prose from scratch to make the physical motivation, experimental protocol, and operational interpretation immediately clear. Qualified the four-delay theorem in the abstract as exact population identifiability of zero, one, or multiple active positive decay rates from consecutive log-ratio differences on the specified grid (with `D / m_0^2` equal to the decay-factor variance whenever a positive rate is active), defined calibration error there as the largest consecutive change in relative log gain, and opened Section 1 with a single-sentence operational summary for experimentalists.
2. **Common-loss calibration and drift-simulation specification (Action Item 2):** Derived `V_-(0)/c_- = B(0)^(1-s) (V_+(0)/c_+)^s` in Eq. (7), stating explicitly how zero-separation runs (`d = 0`) calibrate `c_sigma * B(0)` for the `0.98346` single-delay arm-swap example while `ell(g)` cancels `B(g)` identically. Specified that `drift_inference.py` multiplies `V_-` at delays `j = 0, 2` by `exp(delta)` and reported Monte Carlo standard errors on all simulated rejection frequencies, alongside the zero-signal Wald gradient singularity at `m = (0, 0, 0)`.
3. **Operational separation of model falsification vs. multi-rate exclusion & individual-gain radius (Action Item 3 & Coaching):** Added exact closed-form confidence-box intersection with the closed moment cone `C = {m0 >= m1 >= m2 >= 0, m0*m2 >= m1^2}` (`cone_in_boxes` in `drift_inference.py`, cross-checked against convex second-order-cone optimization and exact rational witnesses in `verify.py`) to separate `outside_cone` from `exclude_one_rate` on the same `(1 - alpha)` simultaneous coverage event. Expanded Table 1 with the stationary Gaussian sinusoidal negative control (`4,851/5,000` ideal and `834/5,000` adverse `outside_cone` at `N = 10^6`, `5,000/5,000` at `N >= 10^7`, `0/5,000` `exclude_one_rate`) alongside the two-rate design (`exclude_one_rate` only). Added the sharp individual-gain Chebyshev radius `|e|/2` (`1/130` for the two-rate design) attained by `(e/2, -e/2, e/2, -e/2)`. Also distinguished intra-shot multi-atom clustering from inter-shot slow-force correlations.
4. **Published Bach et al. apparatus dimensions and version-specific provenance (Action Item 4):** Updated Appendix A and `check_model.py` to the published *New J. Phys.* **15**, 033018 (2013) slit width `62 nm` and center spacing `272 nm` (`0.1840 mrad` fringe period, `0.0920 mrad` first dark minimum, `95.8%` incoherent single-slit ratio), while documenting the `arXiv:1210.6243` nominal dimensions (`50 nm`, `280 nm`) and retaining full SHA-256 provenance for the digitized preprint Fig. 3(d).
5. **Prior-art comparison (Action Item 5):** Cited and compared Guggenheim's fixed-lag differencing for first-order kinetics (*Phil. Mag.* **2**, 538–543, 1926) and Watson's Chebyshev exponential approximation (*IMA J. Numer. Anal.* **10**, 569–582, 1990), delineating which algebraic steps follow from classical precedents and what the two-window filter `A(r) > 0`, rational three-difference Chebyshev radius, and finite-count cone/boundary test add.
6. **Commit-linked replay transcript and Lean 4 declaration map (Action Item 6):** Archived `research/double-slit/replay-transcript.txt` with software versions, file hashes, verbatim numerical outputs, and Lean 4.36.0 `#print axioms` reports, and mapped each of the four `FourGap.lean` theorems (`centered`, `determinant_variance`, `two_rates`, `two_node_construction`) to the exact step it supports.

Version 2 LaTeX SHA-256: `4b9a7dc2fed5c87625c4565c85df3bddd5bf1e97725bd3e51de68a77751467d7`.

---

## Version 1 (Pre-submission author-requested AI reviews — 5 December 2026)

| Reviewer | Finding and revision |
| --- | --- |
| GPT-6.2 Astra, Ultra reasoning | A small alternating change in relative gain seriously inflated the original false-rejection rate. The v1 paper proved the exact adjustment needed to imitate one rate, gave a conservative count-based test, reported its power under drift, and constructed an oscillatory force indistinguishable from an exponential on the sampled grid. |
| Gemini 4 Carbon (`gemini-4-carbon`) | Recommended posting after clarifying the construction of physical gains, the distinction between per-delay and per-difference calibration errors, and the treatment of common attenuation. |
| Kimi K3.1 Pro (`kimi-code/k3.1-pro`) | Verified the analytic identities and requested revisions to the null interpretation, experimental controls, and presentation of the electron image; marked all three addressed in v1. |

Version 1 LaTeX SHA-256: `05769f96f649610f80c8eb7ee8967297eba5bcc2d2e264551389590958d952fe`.
