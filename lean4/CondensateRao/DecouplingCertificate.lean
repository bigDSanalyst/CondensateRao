namespace CondensateRao

inductive ScaleLayer
  | molecularKinase
  | mesoscaleCondensateRao
  | cellularCellGemma
  deriving DecidableEq, Repr

def acceptsQuery (inLength inCharge : Bool) : Bool := inLength && inCharge

theorem refused_when_length_invalid (inCharge : Bool) :
    acceptsQuery false inCharge = false := by
  cases inCharge <;> rfl

theorem refused_when_charge_invalid (inLength : Bool) :
    acceptsQuery inLength false = false := by
  cases inLength <;> rfl

end CondensateRao
