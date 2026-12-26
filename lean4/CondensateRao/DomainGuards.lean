namespace CondensateRao

/-- Fail-closed chain-length domain guard for fixed-length A1-LCD calibration: 134 <= L <= 139. -/
def inLengthDomain (L : Nat) : Bool := (134 <= L) && (L <= 139)

/-- Fail-closed single-component charge guard: |NCPR| <= 3/25 (0.12). -/
def inChargeDomain (ncNum : Int) (L : Nat) : Bool :=
  (L > 0) && (ncNum.natAbs * 25 <= 3 * L)

theorem fus_lcd_rejected : inLengthDomain 163 = false := by decide
theorem rgygg5_length_rejected : inLengthDomain 25 = false := by decide
theorem rgygg5_charge_rejected : inChargeDomain 5 25 = false := by decide
theorem a1_wt_accepted : inLengthDomain 137 = true ∧ inChargeDomain 8 137 = true := by decide

theorem inLengthDomain_implies_bounds {L : Nat} (h : inLengthDomain L = true) :
    134 <= L ∧ L <= 139 := by
  unfold inLengthDomain at h
  simp only [Bool.and_eq_true, decide_eq_true_eq] at h
  exact h

theorem ncpr_zero_accepted {L : Nat} (hL : L > 0) : inChargeDomain 0 L = true := by
  unfold inChargeDomain
  simp [hL]

end CondensateRao
