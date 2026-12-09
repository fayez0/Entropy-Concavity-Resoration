# Revision notes: response to the seven technical issues

1. **Generalized-Gaussian regularity gap — fixed.**  The smooth endpoint theorem is no longer applied directly to `exp(-a|x|^p)` when the density is not `C^4` at the origin.  The paper and notes now introduce a smooth convex mollification `V_{p,epsilon}=a_epsilon(x^2+epsilon^2)^{p/2}` and use the uniform `V'' in L^2(f)` threshold `p>3/2`.  The text explicitly states that no `O(u^6)` density expansion or `C^3` entropy claim is made for the cusp.

2. **Relevance of `A >= 2 delta` — fixed.**  A new corollary shows that it improves the outer-region thresholds from `A_+≈0.05430`, `A_-≈0.005494` to the conditional values `1/26` and `1/208`.  The Gaussian-neighborhood theorem is then explicitly linked to this corollary.

3. **Disjoint Gaussian neighborhoods — clarified.**  The paper and notes now state that the global `||p/phi-1||_infinity` neighborhood does not contain any nonzero `phi(1+a He_4)` member because `He_4` is unbounded.  The two results are described as complementary rather than nested.

4. **Kurtosis window — proved/cited where used.**  The sharp `9/5 <= E X^4 <= 6` range for symmetric variance-one log-concave laws is stated at the load-bearing step and cited to Eskenazis–Nayar–Tkocz's log-concave moment problem.  The half-Gaussian cumulant scaling then gives `-3/10 <= kappa_4 <= 3/4`.  Unused paper references were removed.

5. **Opaque H4 constants — fixed.**  `verify_h4_theorem.py` now computes the four absolute Gaussian moments by splitting at the positive roots of `He_4` and `He_8`, using a polynomial-Gaussian recurrence on each sign interval.  The paper and notes display the resulting values and the conservative ceilings used in the proof.

6. **H4 range — substantially strengthened.**  The theorem now holds for the exact rational signal range `q <= 5/8`, not merely `q <= 1/2`.  At the worst point `a=1/100`, `q=5/8`, one has `epsilon=1/256` and the final exact rational coefficient is `-3703371/10240000 = -0.361657... < -0.1`.  Thus the theorem covers `q <= 4/7` for this explicit family.  The verifier also reports that the same conservative certificate numerically reaches `q≈0.626525`; the theorem uses the simpler exact range `5/8`.

7. **Reproducibility paths / eta precision — fixed.**  All scripts resolve the bundle root from `__file__`; the README commands work from the bundle root.  The displayed local-Gaussian threshold is standardized to `eta_*=0.1884695274...`.

## Statistical-physics reframing update

After the revised theorem bundle was completed, the paper and lecture notes were reframed as a statistical-physics / nonequilibrium-physics manuscript.

Main changes:

1. The title is now **Noise-Induced Restoration of Entropy Concavity Near Gaussian Equilibrium**.
2. The introduction starts from Ornstein--Uhlenbeck/Fokker--Planck relaxation to Gaussian thermal equilibrium.
3. The partial Gaussian smoothing parameter is interpreted as `q=e^{-2 tau}`, the retained nonequilibrium signal fraction after bath contact.
4. The relative score is described as the nonequilibrium thermodynamic force, and relative Fisher information as entropy-production rate.
5. The fourth-Hermite theorem is positioned as a restoration theorem for the leading symmetric Hermite/Sonine mode around equilibrium.
6. A new figure, `thermalization_h4_profiles`, shows the damping of the leading symmetric mode by the factor `q^2`.
7. The lecture notes now begin with the physics picture and introduce the probability terminology afterward.

No theorem statement was weakened. The full symmetric conjecture is still explicitly not claimed.
