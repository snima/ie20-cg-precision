# IE-20 · Formal statement map

Nima Sahraneshinsamani

[Challenge.lean](Challenge.lean) defines the six propositions in namespace IE20. [Solution.lean](Solution.lean) exports their proofs. The last column indicates the mathematical context in the [paper](../ghostbusters-of-the-krylov-cliff.pdf). This is a scope map, not a formal dependency chain for the full theorem.

| Proposition | Export | Context |
| --- | --- | --- |
| BinomialSieveDefectPow4Stmt | binomial_sieve_defect_pow4 | Section 9, fourth-power defect |
| BinomialSieveDefectRpowStmt | binomial_sieve_defect_rpow | Section 9, real-exponent estimate |
| BinomialSieveL1BoundStmt | binomial_sieve_l1_bound | Section 9, coefficient budget |
| DoobDirichletIdentityStmt | doob_dirichlet_identity | Proposition 4.2, ground-state quadratic form |
| DoobSturmLiouvilleTelescopeStmt | doob_sturm_liouville_telescope | Complementary flux identity for tridiagonal eigenvectors |
| XAESplitSecondDerivativeStmt | xae_split_second_derivative | Section 5, discrete difference identity |

[Binomial statements](Proof/BinomialSieve.lean) · [Ground-state identities](Proof/DoobDirichlet.lean) · [Difference identity](Proof/XAESplit.lean)

The identities leave the estimates for the full CG trajectories, error schedules, optimization and uniform constants to the paper. The older source comments refer to the earlier monograph.
