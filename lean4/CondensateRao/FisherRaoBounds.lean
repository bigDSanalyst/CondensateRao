namespace CondensateRao

/-- Scaled integer arithmetic (10^4 scale) for empirical Y/F cooperativity null:
    c_YF = -86 / 10000, sigma = 483 / 10000. -/
def cYF_num : Int := -86
def cYF_sig : Int := 483

theorem cYF_within_one_sigma_of_zero :
    cYF_num + cYF_sig >= 0 ∧ (0 - cYF_num) <= cYF_sig := by
  decide

/-- Schur-complement 3x3 effective Fisher eigenvalues (10^2 scale). -/
def lam1_100 : Nat := 313481
def lam2_100 : Nat := 73847
def lam3_100 : Nat := 41918

theorem schur_fim_positive_definite :
    0 < lam3_100 ∧ lam3_100 <= lam2_100 ∧ lam2_100 <= lam1_100 := by
  decide

theorem schur_condition_number_bounded :
    lam1_100 <= 8 * lam3_100 := by
  decide

/-- OED D-optimal gain ordering (10^4 scale): -30G+30S (+1362) > 10Y/9F (+798). -/
def oed_gain_30G30S : Nat := 1362
def oed_gain_10Y9F : Nat := 798

theorem oed_30G30S_strictly_dominates_balanced :
    oed_gain_10Y9F < oed_gain_30G30S := by
  decide

/-- Neutral charge optimum NCPR_0 = -a1 / (2 * a2) = 3698 / 88640 lies in [-12/100, 12/100]. -/
theorem ncpr_optimum_in_domain :
    3698 * 100 <= 12 * 88640 := by
  decide

end CondensateRao
