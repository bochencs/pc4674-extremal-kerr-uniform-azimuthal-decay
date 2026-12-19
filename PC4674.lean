import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-!
A complex-frequency radial flux calculation for the extremal Kerr scalar equation.
All derivatives below are along a real parameter on the rotated contour.
The conclusions concern the separated equation with the stated end conditions.
-/

open Complex Filter Topology
open scoped ComplexConjugate

namespace KerrRadial

/-- Potential at a point with hyperbolic cosine equal to c. -/
def potential (w z : ℂ) (m b d c : ℝ) : ℂ :=
  (2 * w + 2 * z * c) ^ 2 - (d + b * w ^ 2 - 2 * m * w)

/-- Exact decomposition into the cross term and a multiple of the imaginary frequency. -/
theorem potential_identity (w z : ℂ) (m b d c : ℝ) (hz : z ^ 2 = w * (2 * w - m)) :
    (conj w * potential w z m b d c).im =
      8 * normSq w * z.im * c + d * w.im + (4 - b + 8 * c ^ 2) * normSq w * w.im := by
  have expand : potential w z m b d c =
      (4 - b + 8 * (c : ℂ) ^ 2) * w ^ 2 + 8 * w * z * c -
      d + (2 - 4 * (c : ℂ) ^ 2) * m * w := by
    unfold potential
    rw [add_sq, mul_pow (2 * z) (c : ℂ), mul_pow (2 : ℂ) z, hz]
    ring
  rw [expand]
  simp [pow_two, normSq_apply, mul_re, mul_im]
  ring

theorem potential_lower_bound {w z : ℂ} {m b : ℝ} (d c : ℝ)
    (hw : 0 ≤ w.im) (hb : b ≤ 1) (hz : z ^ 2 = w * (2 * w - m)) :
    8 * normSq w * z.im * c + d * w.im ≤ (conj w * potential w z m b d c).im := by
  rw [potential_identity w z m b d c hz]
  have coeff : 0 ≤ 4 - b + 8 * c ^ 2 := by linarith [sq_nonneg c]
  exact le_add_of_nonneg_right (mul_nonneg (mul_nonneg coeff (normSq_nonneg w)) hw)

theorem potential_pos {w z : ℂ} {m b d : ℝ} (s : ℝ)
    (hw : 0 ≤ w.im) (hw' : w ≠ 0) (hb : b ≤ 1) (hd : 1 / 4 ≤ d)
    (hz : z ^ 2 = w * (2 * w - m)) (hz' : 0 < z.im) :
    0 < (conj w * potential w z m b d (Real.cosh s)).im := by
  have hn := normSq_pos.mpr hw'
  have hc := Real.cosh_pos s
  have hd' : 0 < d := by linarith
  exact lt_of_lt_of_le (by positivity) (potential_lower_bound d (Real.cosh s) hw hb hz)

/-- Real flux formed from a field u and its derivative v. -/
def flux (w : ℂ) (u v : ℝ → ℂ) (s : ℝ) : ℝ :=
  (conj w * (conj (u s) * v s)).im

theorem flux_derivative {s : ℝ} {w q : ℂ} {u v : ℝ → ℂ}
    (hu : HasDerivAt u (v s) s) (hv : HasDerivAt v (-(q * u s)) s) :
    HasDerivAt (flux w u v)
      (-(w.im * normSq (v s)) - (conj w * q).im * normSq (u s)) s := by
  have hc : HasDerivAt (fun x => conj (u x)) (conj (v s)) s :=
    conjCLE.hasFDerivAt.comp_hasDerivAt s hu
  have hh := imCLM.hasFDerivAt.comp_hasDerivAt s ((hc.mul hv).const_mul (conj w))
  have alg : (conj w * (conj (v s) * v s + conj (u s) * -(q * u s))).im =
      -(w.im * normSq (v s)) - (conj w * q).im * normSq (u s) := by
    simp [normSq_apply, mul_re, mul_im]
    ring
  rw [← alg]
  exact hh

/-- An imaginary part of fixed sign forces uniqueness if the flux vanishes at both ends. -/
theorem zero_of_flux_limits {w : ℂ} {Q u v : ℝ → ℂ}
    (hw : 0 ≤ w.im) (hQ : ∀ s, 0 < (conj w * Q s).im)
    (hu : ∀ s, HasDerivAt u (v s) s)
    (hv : ∀ s, HasDerivAt v (-(Q s * u s)) s)
    (left : Tendsto (flux w u v) atBot (𝓝 0))
    (right : Tendsto (flux w u v) atTop (𝓝 0)) : ∀ s, u s = 0 := by
  have hf := fun s => flux_derivative (w := w) (hu s) (hv s)
  have anti : Antitone (flux w u v) := by
    refine antitone_of_deriv_nonpos (fun s => (hf s).differentiableAt) ?_
    intro s
    rw [(hf s).deriv]
    have hkin := mul_nonneg hw (normSq_nonneg (v s))
    have hpot := mul_nonneg (hQ s).le (normSq_nonneg (u s))
    linarith
  have ident : flux w u v = fun _ => 0 :=
    funext fun s => le_antisymm (anti.ge_of_tendsto left s) (anti.le_of_tendsto right s)
  intro s
  by_contra h
  have hd := hf s
  rw [ident] at hd
  have hz := hd.unique (hasDerivAt_const s (0 : ℝ))
  have hpos := mul_pos (hQ s) (normSq_pos.mpr h)
  linarith [mul_nonneg hw (normSq_nonneg (v s))]

theorem flux_limit {w : ℂ} {u v : ℝ → ℂ} {l : Filter ℝ}
    (hu : Tendsto u l (𝓝 0)) (hv : Tendsto v l (𝓝 0)) :
    Tendsto (flux w u v) l (𝓝 0) := by
  have hc : Tendsto (fun x => conj (u x)) l (𝓝 0) := by
    simpa [Function.comp_def] using (continuous_star.tendsto (0 : ℂ)).comp hu
  have h := ((hc.mul hv).const_mul (conj w))
  rw [mul_zero, mul_zero] at h
  exact (continuous_im.tendsto (0 : ℂ)).comp h

/-- Mode exclusion on the rotated contour with zero field and derivative limits. -/
theorem mode_exclusion {w z : ℂ} {m b d : ℝ} {u v : ℝ → ℂ}
    (hw : 0 ≤ w.im) (hw' : w ≠ 0) (hb : b ≤ 1) (hd : 1 / 4 ≤ d)
    (hz : z ^ 2 = w * (2 * w - m)) (hz' : 0 < z.im)
    (hu : ∀ s, HasDerivAt u (v s) s)
    (hv : ∀ s, HasDerivAt v (-(potential w z m b d (Real.cosh s) * u s)) s)
    (ul : Tendsto u atBot (𝓝 0)) (vl : Tendsto v atBot (𝓝 0))
    (ur : Tendsto u atTop (𝓝 0)) (vr : Tendsto v atTop (𝓝 0)) :
    ∀ s, u s = 0 :=
  zero_of_flux_limits (Q := fun s => potential w z m b d (Real.cosh s)) hw
    (fun s => potential_pos s hw hw' hb hd hz hz') hu hv (flux_limit ul vl) (flux_limit ur vr)

/-- Derivative of the modulus when the field is nonzero. -/
noncomputable def slopeAmp (u v : ℝ → ℂ) (s : ℝ) : ℝ := (conj (u s) * v s).re / ‖u s‖

theorem amplitude_derivative {s : ℝ} {u v : ℝ → ℂ}
    (hu : HasDerivAt u (v s) s) (hne : u s ≠ 0) :
    HasDerivAt (fun x => ‖u x‖) (slopeAmp u v s) s := by
  have hc : HasDerivAt (fun x => conj (u x)) (conj (v s)) s :=
    conjCLE.hasFDerivAt.comp_hasDerivAt s hu
  have h : HasDerivAt (fun x => (conj (u x) * u x).re)
      (conj (v s) * u s + conj (u s) * v s).re s :=
    reCLM.hasFDerivAt.comp_hasDerivAt s (hc.mul hu)
  have heq : (fun x => (conj (u x) * u x).re) = (fun x => ‖u x‖ ^ 2) := by
    funext x
    rw [mul_comm, mul_conj, ofReal_re, ← normSq_eq_norm_sq]
  have hval : (conj (v s) * u s + conj (u s) * v s).re = 2 * (conj (u s) * v s).re := by
    simp [mul_re]
    ring
  rw [heq, hval] at h
  have hs := h.sqrt (pow_ne_zero 2 (norm_ne_zero_iff.mpr hne))
  simpa [Real.sqrt_sq (norm_nonneg _), slopeAmp, mul_div_mul_left] using hs

/-- The unit current contributes the inverse cube in the amplitude equation. -/
theorem amplitude_equation {s q : ℝ} {u v : ℝ → ℂ}
    (hu : HasDerivAt u (v s) s) (hv : HasDerivAt v ((q : ℂ) * u s) s)
    (hj : (conj (u s) * v s).im ^ 2 = 1) :
    HasDerivAt (slopeAmp u v) (q * ‖u s‖ + 1 / ‖u s‖ ^ 3) s := by
  have hne : u s ≠ 0 := by
    intro he
    simp [he] at hj
  have hn := norm_ne_zero_iff.mpr hne
  have hc : HasDerivAt (fun x => conj (u x)) (conj (v s)) s :=
    conjCLE.hasFDerivAt.comp_hasDerivAt s hu
  have hp : HasDerivAt (fun x => (conj (u x) * v x).re)
      (conj (v s) * v s + conj (u s) * ((q : ℂ) * u s)).re s :=
    reCLM.hasFDerivAt.comp_hasDerivAt s (hc.mul hv)
  have he : (conj (v s) * v s + conj (u s) * ((q : ℂ) * u s)).re =
      ‖v s‖ ^ 2 + q * ‖u s‖ ^ 2 := by
    simp [← normSq_eq_norm_sq, normSq_apply, mul_re, mul_im]
    ring
  rw [he] at hp
  have hid : ‖u s‖ ^ 2 * ‖v s‖ ^ 2 = (conj (u s) * v s).re ^ 2 + 1 := by
    rw [← normSq_eq_norm_sq, ← normSq_eq_norm_sq, ← normSq_conj (u s), ← normSq_mul, normSq_apply, ← hj]
    ring
  have hai := hp.div (amplitude_derivative hu hne) hn
  have hs : ((‖v s‖ ^ 2 + q * ‖u s‖ ^ 2) * ‖u s‖ - (conj (u s) * v s).re * slopeAmp u v s) /
      ‖u s‖ ^ 2 = q * ‖u s‖ + 1 / ‖u s‖ ^ 3 := by
    unfold slopeAmp
    field_simp
    linarith
  rw [← hs]
  exact hai

/-- A pointwise lower bound, uniform over all positive amplitudes. -/
theorem core_lower_bound {y q t : ℝ} (hy : 0 < y) (ht : 0 < t) (hq : t ^ 4 ≤ q) :
    t ^ 3 ≤ q * y + 1 / y ^ 3 := by
  rcases le_total (t * y) 1 with h | h
  · have hi : t ^ 3 ≤ 1 / y ^ 3 := by
      rw [le_div_iff₀ (by positivity), ← mul_pow]
      simpa using pow_le_pow_left₀ (mul_nonneg ht.le hy.le) h 3
    have hn : 0 ≤ q := le_trans (by positivity) hq
    exact le_add_of_nonneg_of_le (mul_nonneg hn hy.le) hi
  · have hl : t ^ 3 ≤ q * y := by
      have h1 := mul_le_mul_of_nonneg_left h (show 0 ≤ t ^ 3 by positivity)
      have h2 := mul_le_mul_of_nonneg_right hq hy.le
      linarith
    exact le_add_of_le_of_nonneg hl (by positivity)

private theorem gain {f g : ℝ → ℝ} {a b K : ℝ}
    (hf : ∀ s, HasDerivAt f (g s) s) (hab : a ≤ b)
    (hg : ∀ s ∈ Set.Icc a b, K ≤ g s) :
    K * (b - a) ≤ f b - f a := by
  have hc : Continuous f := continuous_iff_continuousAt.mpr fun s => (hf s).continuousAt
  have hd : Differentiable ℝ f := fun s => (hf s).differentiableAt
  have hg' : ∀ s ∈ interior (Set.Icc a b), K ≤ deriv f s := by
    intro s hs
    rw [(hf s).deriv]
    exact hg s (interior_subset hs)
  exact (convex_Icc a b).mul_sub_le_image_sub_of_le_deriv hc.continuousOn
    hd.differentiableOn hg' a ⟨le_rfl, hab⟩ b ⟨hab, le_rfl⟩ hab

/-- On an outward half of the barrier where q is at least t⁴, the slope grows
at least as fast as t⁷ times a cubic in the length. -/
theorem barrier_growth {y v q : ℝ → ℝ} {t h : ℝ}
    (hy : ∀ s, 0 < y s) (hstart : 0 ≤ v 0)
    (ht : 0 < t) (hh : 0 < h)
    (hdy : ∀ s, HasDerivAt y (v s) s)
    (hdv : ∀ s, HasDerivAt v (q s * y s + 1 / y s ^ 3) s)
    (hq : ∀ s ∈ Set.Icc 0 (2 * h), t ^ 4 ≤ q s) :
    t ^ 7 * h ^ 3 / 4 ≤ v (2 * h) := by
  have hv : ∀ s ∈ Set.Icc 0 (2 * h), t ^ 3 * s ≤ v s := by
    intro s hs
    have hinc := gain (K := t ^ 3) hdv hs.1 (fun x hx =>
      core_lower_bound (hy x) ht (hq x ⟨hx.1, hx.2.trans hs.2⟩))
    linarith
  have hyh : ∀ s ∈ Set.Icc h (2 * h), t ^ 3 * h ^ 2 / 4 ≤ y s := by
    intro s hs
    have hb : h / 2 ≤ s := by linarith [hs.1]
    have hinc := gain (K := t ^ 3 * (h / 2)) hdy hb (fun x hx =>
      (mul_le_mul_of_nonneg_left hx.1 (show 0 ≤ t ^ 3 by positivity)).trans
        (hv x ⟨by linarith [hx.1], hx.2.trans hs.2⟩))
    have hp := mul_le_mul_of_nonneg_left hs.1 (show 0 ≤ t ^ 3 * (h / 2) by positivity)
    linarith [hy (h / 2)]
  have hacc : ∀ s ∈ Set.Icc h (2 * h), t ^ 4 * (t ^ 3 * h ^ 2 / 4) ≤
      q s * y s + 1 / y s ^ 3 := by
    intro s hs
    have hs0 : 0 ≤ s := hh.le.trans hs.1
    have hp := hy s
    have hn := hq s ⟨hs0, hs.2⟩
    exact le_add_of_le_of_nonneg (mul_le_mul hn (hyh s hs) (by positivity)
      (le_trans (by positivity) hn)) (by positivity)
  have hinc := gain hdv (show h ≤ 2 * h by linarith) hacc
  have hvh := hv h ⟨hh.le, by linarith⟩
  linarith [show 0 ≤ t ^ 3 * h by positivity]

/-- A solution with unit current must have a large derivative at the far end
of any such half interval with nonnegative initial amplitude slope. -/
theorem barrier_derivative {u v : ℝ → ℂ} {q : ℝ → ℝ} {t h : ℝ}
    (hu : ∀ s, HasDerivAt u (v s) s) (hv : ∀ s, HasDerivAt v ((q s : ℂ) * u s) s)
    (hj : ∀ s, (conj (u s) * v s).im ^ 2 = 1) (hstart : 0 ≤ slopeAmp u v 0)
    (ht : 0 < t) (hh : 0 < h)
    (hq : ∀ s ∈ Set.Icc 0 (2 * h), t ^ 4 ≤ q s) :
    t ^ 7 * h ^ 3 / 4 ≤ ‖v (2 * h)‖ := by
  have hn : ∀ s, u s ≠ 0 := by
    intro s he
    have hc := hj s
    simp [he] at hc
  have hp : ∀ s, 0 < ‖u s‖ := fun s => norm_pos_iff.mpr (hn s)
  have hg := barrier_growth hp hstart ht hh (fun s => amplitude_derivative (hu s) (hn s))
    (fun s => amplitude_equation (hu s) (hv s) (hj s)) hq
  apply hg.trans
  unfold slopeAmp
  rw [div_le_iff₀ (hp _), mul_comm, ← norm_conj (u (2 * h)), ← Complex.norm_mul]
  exact (le_abs_self _).trans (abs_re_le_norm _)

#print axioms barrier_derivative
#print axioms amplitude_equation
#print axioms core_lower_bound
#print axioms potential_identity
#print axioms potential_lower_bound
#print axioms flux_derivative
#print axioms zero_of_flux_limits
#print axioms mode_exclusion

end KerrRadial
