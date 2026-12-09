# Gaussian-noise entropy concavity bundle — statistical-physics version

This bundle accompanies the manuscript **Entropy Concavity Near Gaussian Equilibrium under Gaussian Thermalization** and the companion pedagogical notes. The mathematical results are unchanged in substance from the revised bundle, but the paper and notes have been reframed around Ornstein--Uhlenbeck thermalization, entropy production, and leading Hermite/Sonine nonequilibrium modes.


## December 2026 referee revision

See `REFEREE_REVISION.md` and `response_to_referees/response_to_referees.pdf`. The current all-mixing certificate is $0<a\le10^{-2}$, $0<q\le1$, $aq^2\le1/256$; the numerical verifier and figures are unchanged. In the original verifier output, `q_theorem_max` denotes the sufficient uniform bound at the largest original amplitude, not a global limit on $q$ or a sharp threshold. `physics_patch.tex`, `physics_patch.log`, and `REVISION_NOTES.md` describe earlier revisions and are retained for provenance, not for the current submission.

## Physics-framing update

- The paper now presents Gaussian smoothing as partial thermalization by an Ornstein--Uhlenbeck/Fokker--Planck heat bath, with `q=e^{-2 tau}` the retained signal fraction.
- The relative score is introduced as the nonequilibrium thermodynamic force and relative Fisher information as entropy-production rate.
- The fourth-Hermite theorem is positioned as a rigorous sufficient concavity theorem for the leading symmetric Hermite/Sonine correction to Gaussian equilibrium.
- A new figure, `thermalization_h4_profiles`, shows the $q^2$ damping of the leading symmetric mode.
- The lecture notes now begin with the physical picture before introducing the probability and information-theory dictionary.

## What changed in the previous revision

- The generalized-Gaussian proof no longer applies the smooth endpoint theorem at a cusp.  A direct weak-regularity argument covers all `p > 3/2`.
- The spectral/MMSE inequality `A >= 2 delta` is explicitly connected to the endpoint theorem; when it holds, the mismatch thresholds sharpen to `1/26` and `1/208`.
- The global `L^infinity` Gaussian neighborhood is explicitly distinguished from the fourth-Hermite family; the two classes are not nested.
- The sharp symmetric log-concave fourth-moment window is proved/cited where it is used.
- The fourth-Hermite certificate now evaluates the relevant absolute Gaussian moments by splitting at Hermite roots instead of hiding them behind four loose Cauchy–Schwarz ceilings.
- The rigorous all-weight fourth-Hermite theorem is strengthened from `q <= 1/2` to the exact rational range `q <= 5/8`; in particular it covers `q <= 4/7` for that explicit family.
- Script output paths are resolved relative to each script, so the commands below work from the bundle root or another working directory.
- The displayed value of `eta_*` is standardized to `0.1884695274...`.

## Contents

- `paper/`
  - `main.tex` — JHEP-style manuscript source.
  - `jheppub.sty`, `JHEP.bst` — user-supplied style files.
  - `references_manual.tex` — self-contained bibliography used for compilation here.
  - `references.bib` — BibTeX database for journal workflows.
- `notes/`
  - `research_notes.tex` — detailed physics-friendly pedagogical notes.
  - the same style/bibliography support files.
- `src/`
  - `entropy_concavity.py` — analytic/numerical core routines.
  - `verify_h4_theorem.py` — root-split absolute moments + exact rational final H4 certificate.
  - `validate_formulas.py` — formula/constant validation output.
  - `generate_figures.py` — regenerates all manuscript figures.
  - `run_hermite_search.py` — exploratory search only, not part of any proof.
- `notebooks/entropy_concavity_analysis.ipynb` — executed reproducibility notebook.
- `figures/` — PDF and PNG figure files.
- `outputs/` — machine-readable verification output.
- compiled PDFs at the bundle root.

## Reproduce the analytic checks and figures

From the bundle root:

```bash
python src/verify_h4_theorem.py
python src/validate_formulas.py
python src/generate_figures.py
```

The H4 verifier prints the four positive Hermite-root sets, the four root-split absolute Gaussian moments, the conservative integer ceilings, and the exact rational inequality at `epsilon = 1/256` (`a=1/100`, `q=5/8`).

The exploratory search is intentionally separate:

```bash
python src/run_hermite_search.py --directions 200 --nodes 160
```

It is **not** an exhaustive or interval-certified proof.

## Notebook

```bash
jupyter notebook notebooks/entropy_concavity_analysis.ipynb
```

The notebook has already been executed in the distributed bundle.

## Compile the PDFs

The PDFs in the bundle were compiled with `pdflatex` using the supplied JHEP style.  The sources use a manual bibliography block so that BibTeX is not required for reproducibility in minimal environments.  The user-supplied `JHEP.bst` and `references.bib` are nevertheless included for normal journal workflows.

```bash
cd paper
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex

cd ../notes
pdflatex -interaction=nonstopmode -halt-on-error research_notes.tex
pdflatex -interaction=nonstopmode -halt-on-error research_notes.tex
```

## Rigor versus numerics

The paper labels exploratory calculations explicitly.  The theorem list does **not** include the random Hermite search or the piecewise-convex scan.  The full symmetric entropy-concavity conjecture is not claimed to be solved.
