import Lean

open Lean Meta

namespace RankTwo.Arithmetic

/-- Group integer literal factors outside a product. Associativity and
    commutativity justify the rearrangement, then the kernel multiplies literals. -/
private partial def factors (e : Expr) : List Expr :=
  if e.isAppOfArity ``HMul.hMul 6 then
    factors e.appFn!.appArg! ++ factors e.appArg!
  else [e]

simproc_decl collectIntFactors ((_ : Int) * _) := fun e => do
  let mut constants : Array Expr := #[]
  let mut others : Array Expr := #[]
  let mut coefficient : Int := 1
  for f in factors e do
    if let some n ← getIntValue? f then
      constants := constants.push f
      coefficient := coefficient*n
    else
      others := others.push f
  others := others.qsort Expr.quickLt
  let mul := fun a b => mkApp2 e.appFn!.appFn! a b
  let product := fun (v : Array Expr) => v.extract 1 v.size |>.foldl mul v[0]!
  let symbolic := if others.isEmpty then mkIntLit 1 else product others
  let literal := mkIntLit coefficient
  let rhs := if others.isEmpty then literal else if constants.isEmpty then symbolic else mul literal symbolic
  if rhs == e then return .continue
  if ← isDefEq e rhs then return .done {expr := rhs, proof? := ← mkEqRefl e}
  let raw := if others.isEmpty then product constants else if constants.isEmpty then symbolic
             else mul (product constants) symbolic
  let pf ← mkFreshExprSyntheticOpaqueMVar (← mkEq e raw)
  Lean.Meta.AC.rewriteUnnormalizedRefl pf.mvarId!
  return .done {expr := rhs, proof? := ← instantiateMVars pf}

macro "int_poly" : tactic =>
  `(tactic| (simp (config := {failIfUnchanged := false}) only
       [Int.pow_succ, Int.pow_zero, Int.mul_one, Int.one_mul, Int.mul_zero, Int.zero_mul,
        Int.mul_sub, Int.sub_mul, Int.mul_add, Int.add_mul]
     <;> simp (config := {failIfUnchanged := false}) only [collectIntFactors] <;> omega))

end RankTwo.Arithmetic
