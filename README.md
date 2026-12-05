# Four-delay interference paper

The manuscript proves which four-delay contrast differences can arise from a positive mixture of stationary Gaussian forces with exponential covariances. The electron-coordinate table comes from an experimental figure. The four-delay particle counts are simulated.

## Replay

Run the commands below from the top level of the companion archive or repository. The first command uses only the Python standard library and can run offline with third-party packages disabled.

```sh
python3 -I -S research/double-slit/verify.py
python3 research/double-slit/reproduce_paper.py
python3 research/double-slit/check_model.py
python3 research/double-slit/drift_inference.py
lean +leanprover/lean4:v4.36.0 research/double-slit/FourGap.lean
mkdir -p output/pdf
tectonic -o output/pdf paper/four-gap-interference.tex
```

- `verify.py` checks the one- and two-rate designs in exact rational arithmetic, the calibration margin of 1/65, and 361 examples of the two-rate construction. It integrates the arm-swap and oscillatory examples, verifies the hash of the electron coordinates, and scores the published fit on the held-out band.
- `reproduce_paper.py` refits the electron image and regenerates both vector figures. It prints the held-out scores, the oscillatory control and the original counting study. The counting study uses seed 12052026 and 20,000 simulations per design.
- `check_model.py` checks aperture Fourier integrals, the rectangular arm-swap example and the conditional rubidium bound. It produces a supplementary overview.
- `drift_inference.py` independently optimizes the calibration distance numerically, checks interval feasibility against a linear program, reproduces the 100,000-run drift stress test and generates all twelve entries of Table 1. The seeds are 2839432 for the stress test and 514237 for Table 1, reset for each design.
- Lean checks the finite weighted-variance identity, the two-rate determinant and the two-node construction. The continuous-measure, Gaussian, minimax and statistical arguments are given in the manuscript. The requested certXiv tier is TCB-2 (Reproducible Compute).

The scientific scripts were run with Python 3.9.6, NumPy 2.0.2, SciPy 1.13.1, Matplotlib 3.9.4 and Pillow 11.3.0. Figure extraction used Poppler 26.03.0. The typeset source and companion BibTeX are in `paper/`. Tectonic 0.16.9 accepts `--only-cached` when its TeX cache has been populated. Creation times in figure PDFs can differ on replay.

## Electron image provenance

Roger Bach, Damian Pope, Sy-Hwang Liou, and Herman Batelaan published the underlying electron measurements in *New Journal of Physics* 15, 033018 (2013). The digitization uses Fig. 3(d) on PDF page 8 of the authors' preprint. [Article](https://doi.org/10.1088/1367-2630/15/3/033018) · [Source PDF](https://arxiv.org/pdf/1210.6243)

`bach-3d-centers.csv` contains derived coordinates at intensity thresholds 55, 80 and 110. Each threshold is a new extraction of the same panel. Analyze each threshold separately. Coordinates use the panel's top-left pixel as origin. The two analysis bands use x in [10, 890) and y in [48, 198) or [208, 358). The columns give the threshold, unweighted centroid coordinates, and connected area in pixels. Each component contains between 6 and 50 foreground pixels. These coordinates describe graphical components. Nearby electrons can share a component.

To regenerate the table from the cited PDF, run the following commands.

```sh
curl -fL https://arxiv.org/pdf/1210.6243 -o bach-preprint.pdf
python3 research/double-slit/digitize_bach.py bach-preprint.pdf
```

| Item | SHA-256 |
| --- | --- |
| Source PDF | `3ff2f5358b25586e10469081d9b0a6e07671cced9d3f3a5074e55f5f6c749c74` |
| Embedded figure JPEG | `2fa10bbda640e8e7c18296cae6ce74eee6d42bbd6a318418f5b805ac785d3ca9` |
| Coordinate CSV in this bundle | `64233cf2db0b73099e45e92076af9578dff95404d281a22526782f458efaf0fd` |

## Numerical checks

At threshold 80 the upper band contains 325 components and the lower band 285. The upper-band period is 164.716 figure pixels. The lower-band gain in log likelihood relative to the smooth envelope is 1.564 nats. A separate fit of the lower band gives a 166.171-pixel period. The static image contains no measurements of the proposed delay statistic.

The counting study matches the first three offset-adjusted log ratios for a one-rate and a two-rate design. Their population determinants are 0 and 0.0144. The specified one-sided test rejects in 4.86% and 93.50% of the respective simulations. Direct quadrature of a sinusoidal Gaussian control gives a determinant divided by squared modulation amplitude of −0.06698730. The force model and its controls can be tested with ordinary quantum dynamics.


## What the calibration test covers

At one million independent trials for each gap and sign, an alternating 0.005 log-gain imbalance increased false rejections of a true single rate to 46,900 of 100,000 simulations for the original nominal 5% rule. Proposition 3 gives the exact population adjustment of the three differences required to fit one rate.

The finite-count rule widens simultaneous binomial intervals by the allowed change in log gain between successive delays. With an allowance of 0.005 it rejected zero of 5,000 one-rate experiments in every simulated condition. For the adverse two-rate case it rejected 0, 6 and 4,576 of 5,000 at one, ten and fifty million independent trials per setting. Zero observed rejections in a simulation is compatible with a positive false-rejection probability. The general upper bound follows from simultaneous interval coverage under the model.

The calculation assumes independent Bernoulli trials within settings, a known fringe phase and a valid drift bound. With a failure probability of γ for a calibration that transfers to the science run, the overall error is at most α + γ. Shared shot phases require a shot-level coverage calculation. The grid-alias example shows why equality on one set of delays cannot identify an unrestricted force covariance. The published electron image supplies spatial data only.

## Contributions

Tom Maciejewski posed the research question and requested the independent model reviews and verification. OpenAI Codex assisted with mathematical development, drafting, implementation and revision. GPT-6.2 Astra, Gemini 4 Carbon and Kimi K3.1 Pro reviewed the work. The manuscript contains theory, computations and an exploratory reanalysis of a published figure.
