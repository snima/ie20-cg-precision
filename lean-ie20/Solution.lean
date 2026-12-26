import Challenge
import Proof.BinomialSieve
import Proof.DoobDirichlet
import Proof.XAESplit

/-!
# IE-20 Core Algebraic & Spectral Engines (`Solution.lean`)

Author: Nima Sahraneshinsamani
Exports all machine-checked theorems matching `Challenge.lean` verbatim and
audits their axioms.
-/

namespace IE20

theorem binomial_sieve_defect_pow4 : BinomialSieveDefectPow4Stmt :=
  Proof.binomial_sieve_defect_pow4

theorem binomial_sieve_defect_rpow : BinomialSieveDefectRpowStmt :=
  Proof.binomial_sieve_defect_rpow

theorem binomial_sieve_l1_bound : BinomialSieveL1BoundStmt :=
  Proof.binomial_sieve_l1_bound

theorem doob_dirichlet_identity : DoobDirichletIdentityStmt :=
  Proof.doob_dirichlet_identity

theorem doob_sturm_liouville_telescope : DoobSturmLiouvilleTelescopeStmt :=
  Proof.doob_sturm_liouville_telescope

theorem xae_split_second_derivative : XAESplitSecondDerivativeStmt :=
  Proof.xae_split_second_derivative

#print axioms binomial_sieve_defect_pow4
#print axioms binomial_sieve_defect_rpow
#print axioms binomial_sieve_l1_bound
#print axioms doob_dirichlet_identity
#print axioms doob_sturm_liouville_telescope
#print axioms xae_split_second_derivative

end IE20
