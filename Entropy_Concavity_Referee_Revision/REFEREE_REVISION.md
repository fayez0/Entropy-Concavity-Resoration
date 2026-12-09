# Referee revision — NPB-D-26-02515

Baseline: the actual supplied `Physics Style Paper.zip`, with the original October 12 manuscript in `paper/main.tex`. This is a source-level revision, not a patched or reconstructed PDF. The revised title is **Entropy Concavity Near Gaussian Equilibrium under Gaussian Thermalization**. The revised paper is `paper/main.pdf` (also copied to `Entropy_Concavity_Paper.pdf`).

## Changes responding to the referees

| Location | Correction |
|---|---|
| Title, abstract, Sections 1 and 10, Table 1 | State sufficient concavity rather than demonstrated restoration; explain the restricted role of the leading fourth Hermite mode and distinguish it from moment-matched counterexamples. |
| Lemma 3.2 and Appendix A | Preserve the endpoint formula. The regularized coefficient limits alone do not justify the derivative limit. Derive the expansion and right second derivative for the unregularized density directly, using weighted L2 translation estimates, the cross-entropy expansion and relative entropy. |
| Section 6 | Specify that H=-L is self-adjoint and nonnegative. |
| Section 8, Eqs. (8.1)–(8.5) | Use p_a consistently; define P_a before Eq. (8.2); state the proof's actual sufficient domain, 0<a<=0.01, 0<q<=1, aq^2<=1/256, 0<t<1. The strict curvature bound and all subsequent estimates are unchanged. |
| Section 8 after proof | Clarify the amplitude-dependent sufficient bound min(1,1/(16 sqrt(a))), including the unthermalized limit; 5/8 is a sufficient uniform value, not a sharp threshold. |
| Figures 4 and 5 | Specify a=0.01 (checked against the original plotting script) and explain t↔1-t symmetry. All plot files are unchanged. |
| Discussion and acknowledgments | Correct the Fisher-information phrase and AI disclosure heading. |
| Reference [2] | Update to Luo, arXiv:2609.11418v2 (14 September 2026), which discusses symmetric counterexamples and arbitrarily many moment matches. No new general theorem is claimed. |

## Ancillary materials

- The original short and expanded research notes have been brought into agreement with the revised paper, including the direct weak-regularity proof and the sufficient amplitude condition. All existing derivations unrelated to the reports are retained. Both PDF versions are regenerated, including the existing root-level PDF copies and nested notes source ZIP.
- Both notebooks and the ancillary ZIP are updated only in explanatory Markdown; original code cells and executed outputs are preserved.
- The original numerical Python scripts, figures and machine-readable outputs are preserved byte for byte. In the pre-existing verifier output, `q_theorem_max=5/8` refers to the uniform sufficient value at the maximum amplitude a=0.01, not an upper limit on q for all a or a sharp physical threshold.
- `physics_patch.tex`, `physics_patch.log` and `REVISION_NOTES.md` are historical records of the previous revision, not part of the current manuscript source.
- `response_to_referees/response_to_referees.tex` and its compiled PDF provide the point-by-point response. The original declaration of interests is unchanged.

## Checks

- Recompiled the manuscript (22 PDF pages), short research notes (30), expanded research notes (53), and response letter (2) with pdflatex until labels were stable. No undefined references or overfull boxes in the final compilation logs. Existing style/PDF-bookmark warnings are nonfatal.
- Compared all existing labels in the original and revised manuscript auxiliary files: none missing or renumbered. Appendix A is replaced and therefore has new local equation numbers.
- Verified 31 original script, figure and numerical-output files byte for byte; both notebooks' code cells and outputs are identical.
- Reran the original H4 and formula-verification scripts on a disposable copy. Both passed. The rational coefficient remains -3703371/10240000 = -0.36165732421875 < -0.1. Logs in `verification/`.
- The numerical calculations do not independently certify the new analytic weak-regularity argument; the author should review the proof and the author-responsibility/AI-disclosure statements before submission. The revision clarifies the paper's restricted scope rather than adding new generality, so it does not eliminate Reviewer 1's subjective concern about impact.
