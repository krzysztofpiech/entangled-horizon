import Mathlib

/- Algebraic part only. X,P have vacuum variance 1. The input second
moments and independence of the spectator modes are physical assumptions. -/
namespace HorizonCovariance

-- A row of the real map from one input mode to one output quadrature.
structure Row where
  x : ℝ
  p : ℝ

def flip (u : Row) : Row := ⟨-u.x, -u.p⟩
def dot (u v : Row) : ℝ := u.x*v.x + u.p*v.p
def corr (u v : Row) : ℝ := u.x*v.x - u.p*v.p

-- u,v are the Alice and Bob rows for output i, U,V for output j.
-- b is the vacuum baseline entry, g = cosh(2s)-1, h = sinh(2s).
def sep (b g : ℝ) (u v U V : Row) : ℝ :=
  b + g * (dot u U + dot v V)

def ent (b g h : ℝ) (u v U V : Row) : ℝ :=
  sep b g u v U V + h * (corr u V + corr U v)

-- Pull back the two output rows through the assumed two-mode squeeze.
def mix (c d : ℝ) (u v : Row) : Row :=
  ⟨c*u.x + d*v.x, c*u.p - d*v.p⟩

theorem squeeze_entry (b c d : ℝ) (u v U V : Row) :
    b + dot (mix c d u v) (mix c d U V)
      + dot (mix c d v u) (mix c d V U) - dot u U - dot v V =
    ent b (c^2 + d^2 - 1) (2*c*d) u v U V := by
  simp only [ent, sep, dot, mix, corr]
  ring

theorem phase_pi (b g h : ℝ) (u v U V : Row) :
    sep b g (flip u) v (flip U) V = sep b g u v U V ∧
    ent b g h (flip u) v (flip U) V = ent b g (-h) u v U V := by
  constructor <;> simp only [ent, sep, dot, flip, corr] <;> ring

theorem equality_iff (b g h : ℝ) (u v U V : Row) (hh : h ≠ 0) :
    ent b g h u v U V = sep b g u v U V ↔ corr u V + corr U v = 0 := by
  unfold ent
  constructor
  · intro he
    have hz : h * (corr u V + corr U v) = 0 := by linarith
    exact (mul_eq_zero.mp hz).resolve_left hh
  · intro he
    rw [he, mul_zero, add_zero]

-- Entrywise criterion for the entire 2 by 2 matrix.
theorem matrix_equality_iff (b : Fin 2 → Fin 2 → ℝ) (g h : ℝ)
    (A B : Fin 2 → Row) (hh : h ≠ 0) :
    (∀ i j, ent (b i j) g h (A i) (B i) (A j) (B j) =
      sep (b i j) g (A i) (B i) (A j) (B j)) ↔
    (∀ i j, corr (A i) (B j) + corr (A j) (B i) = 0) := by
  constructor
  · intro he i j
    exact (equality_iff (b i j) g h (A i) (B i) (A j) (B j) hh).mp (he i j)
  · intro he i j
    exact (equality_iff (b i j) g h (A i) (B i) (A j) (B j) hh).mpr (he i j)

#print axioms squeeze_entry
#print axioms phase_pi
#print axioms equality_iff
#print axioms matrix_equality_iff
end HorizonCovariance
