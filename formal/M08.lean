import Lean
set_option autoImplicit false

-- All quantities are natural-number masses; no probability normalization is assumed.
-- Given positive history mass w and positive observation mass q, multiply
-- posterior-minus-prior comparisons by w*q to avoid division.

theorem m08_cross_factor (w p l a : Nat) (h : a = p + l) :
    w * a = w * p + w * l :=
  (congrArg (fun n : Nat => w * n) h).trans (Nat.mul_add w p l)
#print axioms m08_cross_factor

theorem m08_add_mono : ∀ k x y : Nat, x ≤ y → x + k ≤ y + k := by
  intro k
  induction k with
  | zero => intro x y h; exact h
  | succ k ih =>
    intro x y h
    exact Nat.succ_le_succ (ih x y h)
#print axioms m08_add_mono

theorem m08_add_reflect : ∀ k x y : Nat, x + k ≤ y + k → x ≤ y := by
  intro k
  induction k with
  | zero => intro x y h; exact h
  | succ k ih =>
    intro x y h
    exact ih x y (Nat.le_of_succ_le_succ h)
#print axioms m08_add_reflect

theorem m08_threshold (w p l a r q : Nat) (h : a = p + l) :
    w * p ≤ r * q ↔ w * a ≤ r * q + w * l := by
  have hf := m08_cross_factor w p l a h
  constructor
  · intro hp
    exact Eq.mp (congrArg (fun n : Nat => n ≤ r*q+w*l) hf.symm)
      (m08_add_mono (w*l) (w*p) (r*q) hp)
  · intro ha
    exact m08_add_reflect (w*l) (w*p) (r*q)
      (Eq.mp (congrArg (fun n : Nat => n ≤ r*q+w*l) hf) ha)
#print axioms m08_threshold

theorem m08_le_add : ∀ k x : Nat, x ≤ x+k := by
  intro k
  induction k with
  | zero => intro x; exact Nat.le_refl x
  | succ k ih => intro x; exact Nat.le.step (ih x)
#print axioms m08_le_add

theorem m08_nonpositive_information (w p l a r q : Nat)
    (h : a = p + l) (hi : w*a ≤ r*q) : w*p ≤ r*q :=
  (m08_threshold w p l a r q h).mpr
    (Nat.le_trans hi (m08_le_add (w*l) (r*q)))
#print axioms m08_nonpositive_information

-- Explicit constructive arithmetic, avoiding library theorems with propext.
private theorem m08_swap_middle (a b c : Nat) : a+b+c = a+c+b :=
  (Nat.add_assoc a b c).trans
    ((congrArg (fun n : Nat => a+n) (Nat.add_comm b c)).trans
      (Nat.add_assoc a c b).symm)

private theorem m08_zero_mul (b : Nat) : 0*b = 0 := by
  induction b with
  | zero => rfl
  | succ b ih => exact ih

private theorem m08_succ_mul (a b : Nat) : (a+1)*b = a*b+b := by
  induction b with
  | zero => rfl
  | succ b ih =>
    change (a+1)*b+(a+1) = (a*b+a)+(b+1)
    calc
      _ = (a*b+b)+(a+1) := congrArg (fun n : Nat => n+(a+1)) ih
      _ = _ := congrArg (fun n : Nat => n+1) (m08_swap_middle (a*b) b a)

private theorem m08_mul_comm : ∀ a b : Nat, a*b = b*a := by
  intro a
  induction a with
  | zero => intro b; exact m08_zero_mul b
  | succ a ih =>
    intro b
    calc
      _ = a*b+b := m08_succ_mul a b
      _ = b*a+b := congrArg (fun n : Nat => n+b) (ih b)
      _ = _ := rfl

-- The binary failure-branch covariance identity, expressed without subtraction.
-- w=q+s and r=a+k partition history mass and residual mass respectively.
theorem m08_covariance_balance (w q s r a k : Nat)
    (hw : w = q+s) (hr : r = a+k) : w*a+w*k = r*q+r*s := by
  calc
    _ = w*(a+k) := (Nat.mul_add w a k).symm
    _ = w*r := congrArg (fun n : Nat => w*n) hr.symm
    _ = (q+s)*r := congrArg (fun n : Nat => n*r) hw
    _ = r*(q+s) := m08_mul_comm (q+s) r
    _ = _ := Nat.mul_add r q s
#print axioms m08_covariance_balance

-- Two equally weighted states with complementary successes:
-- prior residual 1/2, posterior after c fails 1.
theorem m08_anticorrelated : ¬ ((2:Nat)*1 ≤ 1*1) := by decide
#print axioms m08_anticorrelated
