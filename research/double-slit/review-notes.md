# Review and revision record

**Manuscript** — *From double-slit fringes to a four-delay test of force correlations*, 5 December 2026. These were author-requested AI reviews before submission.

| Reviewer | Finding and revision |
| --- | --- |
| GPT-6.2 Astra, Ultra reasoning | A small alternating change in relative gain seriously inflated the original false-rejection rate. The revised paper proves the exact adjustment needed to imitate one rate, gives a conservative count-based test, reports its power under drift, and constructs an oscillatory force indistinguishable from an exponential on the sampled grid. A second check supported posting as a methods paper. |
| Gemini 4 Carbon (`gemini-4-carbon`) | Recommended posting after clarifying the construction of physical gains, the distinction between per-delay and per-difference calibration errors, and the treatment of common attenuation. The revision gives gains bounded by one and states the conditions for cancellation and calibration. |
| Kimi K3.1 Pro (`kimi-code/k3.1-pro`) | Verified the analytic identities and requested major revisions to the null interpretation, experimental controls and presentation of the electron image. The manuscript now treats static and common losses explicitly, describes calibration transfer and shot-level dependence, and places the spatial analysis in an exploratory appendix. In a follow-up on the final source, Kimi marked all three objections addressed and supported release as a theory and simulation preprint. |

The isolated computational replay recovered all twelve entries of Table 1, all three held-out image scores, the two Wald-test stress counts and the standard-library verifier's exact checks. Lean 4.36.0 verified the four finite algebraic identities. The simulated counts forecast experimental sensitivity. The only experimental input analyzed here is the published, processed electron image.

Final LaTeX SHA-256: `05769f96f649610f80c8eb7ee8967297eba5bcc2d2e264551389590958d952fe`.
