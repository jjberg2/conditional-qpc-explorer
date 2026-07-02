# Conditional Q_PC explorer (two-population toy)

An interactive Shiny app illustrating how the conditional Q_PC tests in the
mean / reaction-norm framework work, built on a two-population worked example of
the mean / reaction-norm conditional-Q_PC framework.

## Run

```r
# from this directory
shiny::runApp(".")
# or
R -e "shiny::runApp('conditionalQpcApp')"   # from the qpcMulti/ parent
```

Requires `shiny`, `bslib`, and `ggplot2` (no `quaint`: this toy uses the
closed-form Q_PC with known variances rather than PC-based V_A estimation).

## What it shows

Two populations A, B sit at the tested PC eigenvector **U = (−½, +½)**
(λ = 1). The projection of any trait vector is the between-population contrast
`X(Z) = (Z_B − Z_A)/2`, i.e. the slope of its line in the trait-vs-PC plots.

**Controls**

- **Z₁, Z₂ sliders** (env-specific trait in each population, ±5) and the coupled
  **Z_M, Z_R sliders** (mean = ½(Z₁+Z₂); reaction norm = Z₁−Z₂). Moving either
  group moves the other; combinations that would push Z₁/Z₂ past ±5 are clamped.
- **V_A1, V_A2** log sliders (0.1–10, 1 centered) and genetic correlation **r**
  (C_A12 = r·√(V_A1 V_A2)). Transformed components V_AM, V_AR, C_AMR follow.

**Plots**

1. **Environment panel** — observed Z₁, Z₂ lines; checkbox overlays add the
   conditional-mean line + ±2 SD envelope for Z₁|Z₂, Z₂|Z₁ (and unconditional).
2. **Mean/reaction-norm panel** — observed Z_M, Z_R lines; overlays for Z_M|Z_R
   (the note's invariance case), Z_R|Z_M, and unconditional.
3. **Q_PC summary** — all eight statistics against the N(0,1) reference with the
   |z| < 1.96 band shaded; bars beyond it are highlighted.

The shaded **bow-ties** are the ±2 SD neutral envelopes for the tested contrast:
they pivot at the grand mean (x = 0) because only the contrast (slope), not the
level, is tested. An observed line leaving its bow-tie corresponds to |Q| > 2.

## Notes

- Because the reaction norm is fixed as Z₁−Z₂ (no orientation toggle),
  `Q(Z_M|Z_R)` is the invariant statistic from the note; you can confirm the
  invariance by hand-entering the flipped reaction norm and seeing it unchanged.
- Special cases: V_A1 = V_A2 ⇒ C_AMR = 0 ⇒ `Q(Z_M|Z_R)` equals unconditional
  `Q(Z_M)`; r = 0 ⇒ `Q(Z₁|Z₂)` equals unconditional `Q(Z₁)`.
