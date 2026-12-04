# Answers to claude.txt (2026-12-04)

Edits were made in `main.tex` and `bibliography.bib` (not committed). LaTeX is not installed on this Mac, so the thesis was **not compiled**. A script confirmed that every `\ref` and `\cite` resolves. Please compile once in your usual setup and report anything that breaks.

---

## 1. ε → k in chapter 4

Done: 109 replacements. S₋ε, S₊ε became S₋ₖ, S₊ₖ with k>0, and λ(ε), εᵅ and O(ε²) became λ(k), kᵅ and O(k²). Chapter 5 and the Conclusion used the same ε, so they were changed too, to stay consistent.

One ε meant something else: the tiny shift (10⁻¹⁴) in the stationary-point search. Turning it into k would have been wrong, so it was renamed δ.

The ε's left in chapters 1 and 3 mean other things (the radius of a ball in the conic structure theorem, the signs εᵢ in §3.6) and were not changed.

---

## 2. Is "semi-quasihomogeneous" needed?

Yes. Two of the ten test surfaces are not quasi-homogeneous:

- **x²+y²−z²+xyz:** the square terms force all weights to be ½, and then xyz has weighted degree 3/2.
- **x³+y³+z²+x²:** the principal part is x²+y³+z² with weights (½, ⅓, ½), and x³ has weighted degree 3/2.

Only their principal parts are quasi-homogeneous, which is exactly the semi-quasihomogeneous situation. The program also checks exactly this condition: it computes weights from the Taylor terms and tests only the principal part. The definition was kept, and a short paragraph was added after it explaining why quasi-homogeneous alone would be too narrow.

---

## 3. Chapters 1–3

### Really bad (fixed)

- **Dual Contouring paragraph (chapter 2):** it said the vertex is placed in the cell where the *gradient field* changes sign. It is placed in cells where the *scalar field* changes sign. Corrected.

### Just bad (not changed, your decision)

- **Sections 1.4–1.5 are off-topic.** They discuss dynamical systems (piecewise-smooth systems, Shilnikov unfoldings), not implicit surfaces. However, the weighted blowup map (ρ^αᵢ x̄ᵢ) is exactly the scaling Φₜ used in chapter 4, so one sentence linking them would justify keeping the section.
- **Unfolding normal form:** the parameters are called Λ=(λ₁,λ₂,λ₃), but the formula uses λ, m, n (probably a garbled λ, μ, ν).
- **Sign convention:** chapter 1 says inside means f<0, but the Marching Cubes definition says inside means f≥c.
- **Trilinear interpolation:** a "theorem" calls it "piecewise linear along each axis"; inside one voxel it is linear along each axis.
- **"Curvature Behavior":** this "definition" doesn't define anything.
- **Notation in §3.6:** εᵢ is used for signs; sᵢ would be clearer.
- **Typos:** "This scheme form", "hidde", "algorithms eliminates", and the sentence "…used in Unfolding,".
- **Missing text:** the Introduction (`00-intro.tex`) is still empty, and the abstracts in `intro.tex` are placeholders.

---

## 4. Chapter 5 references

Ten broken references pointed to propositions and theorems that no longer exist. All now point to the existing sections or equations:

| Old reference | Now points to |
|---|---|
| Table normal-forms | Section "Normal Forms" in chapter 1 (a `\label{sec:normal-forms}` was added there; this is invisible in the PDF) |
| Proposition fate | Eq. (at-origin), Section "One-Parameter Families" |
| Proposition linear | Section "Linear Perturbations of Diagonal Cubic Cones" |
| Proposition self-similar | Eq. (self-similar) |
| Proposition second-order | Section "Expected Behaviour" (chapter 4) |
| Proposition mc-vertices | Section "Differential Properties in Polygonization" (chapter 2) |
| Example tjurina-A1 | Section "Essential and Inessential Perturbations" |
| Theorem Milnor–Orlik and Theorem Saito | Removed; replaced by a short argument (see below) |
| Eq. reflection | Replaced by the reflection z ↦ −z stated in the text |

Two needed rewording:

- **Milnor–Orlik and Saito theorems:** these are gone, so the text now says that the computed Milnor numbers agree with the indices of the normal forms. For τ=μ it now gives a short self-contained argument. For the eight quasi-homogeneous surfaces, the Euler relation F = wₓx∂ₓF + w_y y∂_yF + w_z z∂_zF puts F into the ideal of its partial derivatives, so the Tjurina and Milnor algebras coincide. The other two surfaces are right equivalent to A₁ and A₂, and μ and τ do not change under right equivalence.
- **The reflection equation:** gone, so the text now states the reflection z ↦ −z directly.

The same broken references in the Conclusion were also fixed.

---

## 5. Bibliography

- **Language:** the only non-English cited source was Łojasiewicz 1959 (French). It was removed; Bochnak–Coste–Roy, already cited at the same theorem, covers it.
- **Count:** cut from 41 to 28 cited sources, and `bibliography.bib` now holds only those 28. The old, longer file is in git history.
- **Removed as redundant (another source cited in the same sentence already supports the claim):** Milnor 1968, Bruce–Wall, Arnold vol. 2, Hatcher.
- **Removed for standard facts:** Umehara (Whitney umbrella, whose gradient is computed in the text), Nocedal (Newton's method), Draper (least squares), Jones (signed distance fields).
- **Replaced:** Rockafellar by Cignoni (the Metro paper defines the Hausdorff distance), and Nielson 2008 by Wenger.

The full list per chapter, as it now stands:

- **Chapter 1:** Bloomenthal 2000, Dimca, Milnor 1963, Greuel–Lossen–Shustin, Arnold vol. 1, Bochnak–Coste–Roy, Kristiansen–Hogan, Ibáñez–Rodríguez
- **Chapter 2:** Bloomenthal 1997, Lorensen–Cline, Frisken, Goldberg, Wenger, Bærentzen, Nielson–Hamann, Ju, Kobbelt, Botsch, Cignoni, Edelsbrunner, Chernyaev, Lewiner, Plantinga–Vegter, Stander–Hart
- **Chapter 3:** no new sources beyond chapters 1–2
- **Chapter 4:** Ericson, Greuel–Pfister, Griewank, PMP library

One to two per chapter isn't realistic without also dropping:

- **Figure sources:** Bloomenthal 2000, Kristiansen, Wenger, Bærentzen, Nielson–Hamann.
- **Sources of the theorems stated in the thesis.**

The next candidates for removal are:

- **Kristiansen and Ibáñez,** if sections 1.4–1.5 are trimmed.
- **Goldberg, Kobbelt, Plantinga–Vegter and Stander–Hart.**

Keep Chernyaev and Lewiner until the "compare with existing algorithms" part is decided. The Bloomenthal 2000 entry has odd metadata ("journal = Unchained Geometry, Seattle"); please check it.

---

## 6. Figures

Three figures were added, all built from stored data or plain TikZ:

1. **Chapter 4, next to Algorithm 1:** a TikZ diagram of the weighted cone patch (box B, boundary loops, rings Φ_{t_j}(loop), common vertex P) for a double cone.
2. **Chapter 5, cusp section:** a log–log plot of the measured distance for x²+y²+z³+kz on both sides of k=0, with the fitted lines 1.00|k|^0.500 and 0.40|k|^0.739 (data from `data/a2_z_*_res128.dat`).
3. **Chapter 5, "How to Read the Results":** the sampled distance on the exact surfaces versus the mesh-to-mesh distance at N=32, 64, 128, for x³+y³+z³+kx with k>0 (data from `data/fermat_x_pos_res*.dat`).

The old self-similarity figure was not used: its three "different k" data files (`data/slice_selfsim_a/b/c.dat`) are byte-identical, so the figure would be misleading.

Screenshots worth taking in your viewer:

1. 3D views of the four representative surfaces at k=0: the double cone x²+y²−z²+xyz, the horn x²+y²+z³, the three-line D₄ point x²+y³−3yz², the Fermat cone x³+y³+z³.
2. Marching Cubes versus cone patch in 3D on x²+y³−3yz²: three separate pieces versus joined at P.
3. The horn x²+y²+z³+kx at k=0.01, showing the thin spike that Marching Cubes misses.
4. Optionally, the Whitney umbrella x²−y²z for chapter 1.

---

## 7. Contribution of the thesis

1. **Theory of perturbations F+kG near isolated singularities:**
   - a rate estimate from the weights, exact for homogeneous F and G;
   - what happens at P, decided by the order of G;
   - which perturbations matter, via the Tjurina algebra;
   - closed-form singular points for diagonal cubic cones.
2. **A systematic study measured on exact surfaces, not mesh to mesh:**
   - 144 surface–perturbation pairs at three resolutions;
   - 253 of 268 measured rates match the prediction, and the other 15 are explained;
   - the Milnor-number check holds in all 2592 cases;
   - a direction search found special perturbations on the non-diagonal cones that create singular points and could not be guessed by hand.
3. **A clear negative result:** interpolating between S₋ₖ and S₊ₖ is second-order accurate away from P but doesn't improve the rate near P.
4. **The method, the weighted cone patch:**
   - correct topology in all 600 runs, where Marching Cubes fails on two surfaces;
   - P is a vertex of the mesh;
   - about 4× smaller error near P (up to 7×);
   - in the hybrid version it also works from S±k alone.
5. **The C++ implementation and viewer.**

The current limits are worth stating openly: the comparison is only against Marching Cubes, and the implementation handles principal parts up to degree 3. This can be written into the empty Introduction on request.

---

## 8. Is the geometric error a Hausdorff distance?

The concern is correct: it is an estimate, and the code (`src/analysis/ExactDistance.h`) confirms it. There are two error sources, pulling in opposite directions:

- **Each closest point is found by Newton's method from two starting points.** The point found really lies on the surface, so each distance can be too large if Newton finds a point that isn't the nearest one.
- **The maximum is taken over finitely many samples.** That can only be too small if the farthest point lies between samples.

The data shows both effects. For most cases the value changes by at most 1.3% when the sample set comes from the N=32, 64 or 128 mesh (4% for x³+y³+z³+kx², k>0). For the thin spike of x²+y²+z³+kx it changes by 13%, and there the coarsest sampling gives the *largest* value (0.0137 at N=32 against 0.0118 at N=128). More samples cannot lower a maximum, so a closest-point computation must be overshooting.

**What was changed (text only, no rerun needed):**

- Chapter 4 now defines the "sampled local Hausdorff distance" d̂(k) and explains both error sources.
- Chapter 4 also states precisely which mesh points are used as samples (vertices, centroids, and a finer grid near P).
- The chapter 5 captions and text use that name, and the rates and constants are stated as fitted to d̂(k).
- "How to Read the Results" reports the sampling check above.

**To make it more reliable (a minor change, not a major one):**

- **Robust closest points:** start Newton from more points, e.g. the 5–10 nearest samples, and keep the smallest distance.
- **Denser sampling:** sample all triangles densely, not just those within three grid cells of P.
- **Convergence check:** report how much d̂ changes when the sampling is doubled.

These changes all go in one file, `src/analysis/ExactDistance.h`, plus a rerun of about 17 + 7 minutes and regenerated tables. Small changes in the numbers are expected, mostly for the spike, with the same conclusions. A guaranteed exact Hausdorff distance would need interval arithmetic, which *would* be a major change, and a master's thesis doesn't need it.

---

## 9. Compare with existing algorithms

Left open, as requested, until you have discussed it with your supervisor.
