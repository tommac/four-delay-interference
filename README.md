# Four-delay interference paper (v2)

Measuring swapped-arm and unswapped-arm fringe visibilities across four equally spaced delays tests how dephasing forces correlate in time: for stationary Gaussian positive mixtures of exponential decays, the consecutive differences of four exact population log-visibility ratios separate zero, one, and multiple active positive decay rates, while finite counts with bounded calibration drift can falsify the entire positive-mixture class or exclude the zero-or-one-rate hypothesis within it at a stated error level. The electron-coordinate table comes from a published experimental figure; all four-delay particle counts are simulations.

## Replay

Run the commands below from the top level of the companion archive or repository. The first command uses only the Python standard library and runs offline with third-party packages disabled. A commit-linked execution record capturing verbatim outputs, software versions, file SHA-256 digests, and Lean axiom reports is archived in `research/double-slit/replay-transcript.txt`.

```sh
python3 -I -S research/double-slit/verify.py
python3 research/double-slit/reproduce_paper.py
python3 research/double-slit/check_model.py
python3 research/double-slit/drift_inference.py
lean +leanprover/lean4:v4.36.0 research/double-slit/FourGap.lean
mkdir -p output/pdf
tectonic -o output/pdf paper/four-gap-interference.tex
```

- `verify.py` checks the one- and two-rate designs in exact rational arithmetic, the per-difference calibration margin `1/65` and per-delay individual-gain margin `1/130`, exact rational box–cone witnesses separating inside-cone from outside-cone triples, and `361` examples of the two-rate converse construction. It integrates the arm-swap and oscillatory examples, verifies the published Bach incoherent intensity ratio (`0.9580`), verifies the SHA-256 hash of `bach-3d-centers.csv`, and scores the published fit on the held-out band.
- `reproduce_paper.py` refits the electron image and regenerates both vector figures (`electron-profile.pdf` and `gap-signature.pdf`). It prints the held-out scores, the sinusoidal control quadrature, and the zero-drift counting study (`20,000` simulations per design, seed `12052026`, with exact rejection counts and Monte Carlo standard errors).
- `check_model.py` checks aperture Fourier integrals for the published Bach et al. (*New J. Phys.* 2013) slit geometry (`62 nm` width, `272 nm` center-to-center spacing), the single-delay arm-swap target normalized by `c_sigma * B(0)`, and the conditional rubidium ceiling.
- `drift_inference.py` implements both `one_rate_in_boxes` and `cone_in_boxes` to separate `exclude_one_rate` (inside the closed moment cone `{m0 >= m1 >= m2 >= 0, m0*m2 >= m1^2}`, outside zero-or-one-rate sequences) from `outside_cone` (disjoint from the entire positive-mixture cone). It cross-checks box feasibility against linear and convex second-order-cone programs, optimizes the Chebyshev calibration distance numerically, runs the `100,000`-replicate Wald drift stress test (`V_-` scaled at delays `j=0,2`, seed `2839432`), and generates all `18` cells of Table 1 (`5,000` replicates per cell, seed `514237`, across one-rate, two-rate, and sinusoidal negative-control designs).
- `FourGap.lean` verifies the four finite commutative-ring identities in Lean `4.36.0` (core library only). The declared certXiv tier is `TCB-2` (Reproducible Compute).

## Lean 4 formal declaration map (`FourGap.lean`)

| Declaration | Algebraic identity verified (over any `CommRing R`) | Manuscript step supported | Axioms (`#print axioms`) |
| --- | --- | --- | --- |
| `FourGap.centered` | `∑ w_i (q_i - r)^2 = ∑ w_i q_i^2 - 2 r ∑ w_i q_i + r^2 ∑ w_i` | Centered second-moment expansion in Theorem 2 | `[propext, Classical.choice, Quot.sound]` |
| `FourGap.determinant_variance` | `(∑ w_i) r = ∑ w_i q_i → m_0 m_2 - m_1^2 = m_0 ∑ w_i (q_i - r)^2` | Finite-sum Hankel determinant–variance identity underlying Eq. (10), `D / m_0^2 = Var_P(q)` | `[propext, Classical.choice, Quot.sound]` |
| `FourGap.two_rates` | `(a+b)(a x^2 + b y^2) - (a x + b y)^2 = a b (x - y)^2` | Two-component determinant `D = w_1 w_2 (q_1 - q_2)^2` in Sections 3–4 | `[propext, Classical.choice, Quot.sound]` |
| `FourGap.two_node_construction` | `p(b-a) = b-r ∧ v = (r-a)(b-r) → p a + (1-p) b = r ∧ p a^2 + (1-p) b^2 = r^2 + v` | Moment-matching ring algebra for the two-node converse in Theorem 2 | `[propext, Classical.choice, Quot.sound]` |

Existence of interior nodes `0 < x < R < y < 1` and weights `p ∈ (0, 1)` from `0 < v < R(1-R)`, strict positivity of the window filter `A(r) > 0`, extension to general Borel measures, Gaussian phase averaging, Proposition 3's Chebyshev optimality, and Clopper–Pearson simultaneous coverage rest on the manuscript proofs and numerical cross-checks.

The replay environment uses Python `3.9.6`, NumPy `2.0.2`, SciPy `1.13.1`, Matplotlib `3.9.4`, Pillow `11.3.0`, Poppler `pdfimages` `26.03.0`, Lean `4.36.0`, and Tectonic `0.16.9`.

## Electron image provenance

Roger Bach, Damian Pope, Sy-Hwang Liou, and Herman Batelaan published the electron diffraction experiment in *New Journal of Physics* **15**, 033018 (2013), reporting `600 eV` electrons (`50.054 pm` wavelength), slit width `62 nm`, and center-to-center slit spacing `272 nm` (`0.1840 mrad` ideal fringe period and `0.9580` incoherent single-slit ratio at the first two-slit dark minimum; the earlier preprint `arXiv:1210.6243` listed nominal `50 nm` and `280 nm`). Because the detector image was magnified by an electrostatic lens without a pixel-to-angle calibration on the cumulative display, our pixel-bin conditional multinomial fit uses no value of `(a, d)`. Pixel digitization uses Fig. 3(d) on PDF page 8 of the preprint (`arXiv:1210.6243`). [Article](https://doi.org/10.1088/1367-2630/15/3/033018) · [Source PDF](https://arxiv.org/pdf/1210.6243)

`bach-3d-centers.csv` contains derived component centroids at intensity thresholds `55`, `80`, and `110` (`x` in `[10, 890)`, `y` in `[48, 198)` or `[208, 358)`, area `6–50` pixels). Nearby spots can merge into one graphical component.

```sh
curl -fL https://arxiv.org/pdf/1210.6243 -o bach-preprint.pdf
python3 research/double-slit/digitize_bach.py bach-preprint.pdf
```

| Item | SHA-256 |
| --- | --- |
| Source PDF (`arXiv:1210.6243`) | `3ff2f5358b25586e10469081d9b0a6e07671cced9d3f3a5074e55f5f6c749c74` |
| Embedded figure JPEG | `2fa10bbda640e8e7c18296cae6ce74eee6d42bbd6a318418f5b805ac785d3ca9` |
| Coordinate CSV (`bach-3d-centers.csv`) | `64233cf2db0b73099e45e92076af9578dff95404d281a22526782f458efaf0fd` |

## Contributions

Tom Maciejewski posed the research question and requested independent model reviews and reproducible verification. OpenAI Codex and Google Antigravity assisted with mathematical development, software, manuscript drafting, and v2 revision. GPT-6.2 Astra, Gemini 4 Carbon, and Kimi K3.1 Pro provided model-based critiques.
