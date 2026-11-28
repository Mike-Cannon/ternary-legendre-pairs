import Mathlib.Data.Complex.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic

namespace Legendre

abbrev Word (n : Nat) := Vector (Fin 3) n

-- Exponents 0, 1, 2 denote 1, ω, ω² respectively.
noncomputable def phase (r : Fin 3) : ℂ :=
  if r = 0 then 1 else
    ⟨-1/2, if r = 1 then Real.sqrt 3 / 2 else -(Real.sqrt 3 / 2)⟩

theorem phase_diff (x y : Fin 3) :
    phase (x - y) = phase x * star (phase y) := by
  fin_cases x <;> fin_cases y <;> apply Complex.ext <;>
    simp +decide [phase] <;> norm_num [Complex.mul_re, Complex.mul_im, Complex.star_def] <;>
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]

def differences {n} (a : Word n) (s : Fin n) : List (Fin 3) :=
  (List.finRange n).map fun j => a[j] - a[j + s]

noncomputable def paf {n} (a : Word n) (s : Fin n) : ℂ :=
  ((List.finRange n).map fun j => phase a[j] * star (phase a[j + s])).sum

def IsPair {n} (a b : Word n) : Prop :=
  ∀ s : Fin n, s.val ≠ 0 → paf a s + paf b s = -2

-- Store a + bω as the integer pair (a,b), using ω² = -1 - ω.
def coeff : Fin 3 → ℤ × ℤ
  | 0 => (1,0)
  | 1 => (0,1)
  | _ => (-1,-1)

def total (xs : List (Fin 3)) : ℤ × ℤ := (xs.map coeff).sum

noncomputable def evalCoeff (p : ℤ × ℤ) : ℂ := p.1 + p.2 * phase 1

private theorem total_sound (xs : List (Fin 3)) :
    evalCoeff (total xs) = (xs.map phase).sum := by
  induction xs with
  | nil => simp [evalCoeff, total]
  | cons x xs ih =>
    simp only [total, List.map_cons, List.sum_cons] at *
    rw [← ih]
    fin_cases x <;> apply Complex.ext <;>
      norm_num [coeff, evalCoeff, phase, Complex.mul_re, Complex.mul_im] <;> ring

def Check {n} (a b : Word n) : Prop :=
  ∀ s : Fin n, s.val ≠ 0 →
    total (differences a s ++ differences b s) = (-2,0)

theorem check_sound {n} (a b : Word n) (h : Check a b) :
    ∀ s : Fin n, s.val ≠ 0 → paf a s + paf b s = -2 := by
  intro s hs
  have e := total_sound (differences a s ++ differences b s)
  rw [h s hs] at e
  simpa [differences, paf, evalCoeff, List.map_map, Function.comp_def, phase_diff] using e.symm

def publishedA : Word 32 := #v[0,1,0,0,0,0,1,0,2,2,1,1,2,1,2,1,0,1,1,0,2,2,1,2,0,1,0,2,1,2,2,2]
def publishedB : Word 32 := #v[0,0,1,2,1,0,0,0,2,2,2,2,0,0,1,2,0,1,1,2,1,2,1,1,0,2,1,1,2,2,0,1]

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem published32 : IsPair publishedA publishedB :=
  check_sound _ _ (by unfold Check; decide)

#print axioms published32

def rediscoveredA : Word 32 := #v[2,0,2,2,2,1,0,2,1,0,1,0,0,1,2,1,2,1,2,0,0,1,1,0,0,1,2,0,2,2,1,1]
def rediscoveredB : Word 32 := #v[1,0,2,2,1,1,1,0,2,1,2,2,2,2,0,2,2,1,0,1,1,1,2,0,0,0,1,0,1,2,0,0]

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem rediscovered32 : IsPair rediscoveredA rediscoveredB :=
  check_sound _ _ (by unfold Check; decide)

#print axioms rediscovered32

def liftedA : Word 32 := #v[0,1,0,0,0,0,1,0,2,2,1,1,2,1,2,1,0,1,1,0,2,2,1,2,0,1,0,2,1,2,2,2]
def liftedB : Word 32 := #v[0,2,0,1,1,2,2,1,0,2,2,1,2,1,2,2,0,1,2,0,0,1,1,1,1,0,0,0,2,1,2,0]

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem gpuLift32 : IsPair liftedA liftedB :=
  check_sound _ _ (by unfold Check; decide)

#print axioms gpuLift32
end Legendre


