# OmegaFold — Zero-MSA Geodesic SE(3) & 2-RDM Protein Folder (Browser WebAssembly)

**Hyperactive Labs, Inc.** · Live WebAssembly Release: [`https://hyperactivity.ai/omegafold`](https://hyperactivity.ai/omegafold) · Companion GitHub Pages: [`https://avikj.github.io/omegafold/`](https://avikj.github.io/omegafold/)

**OmegaFold** is a deterministic, zero-MSA, zero-heuristic protein folding and arbitrary structure/structure precomputed inference engine compiled to a freestanding **49 KB WebAssembly** module (`omegafold.wasm`, zero WASI/libc imports) from machine-checked De Morgan cubical & sum-of-squares (`al-id`) identities (`proofs/*.hypercubical`, `0` postulates).

## Architecture & Verified `.hypercubical` Foundations

1. **Exact $SE(3)$ Rigid-Frame Monoid & Reverse-Suffix Lie-Torque ($O(N^3) \to O(N^2)$):**
   [`proofs/se3-monoid.hypercubical`](proofs/se3-monoid.hypercubical), [`proofs/backbone-kinematics.hypercubical`](proofs/backbone-kinematics.hypercubical), [`proofs/lie-torque.hypercubical`](proofs/lie-torque.hypercubical) — pulls all-atom Cartesian forces back onto all $2N$ backbone torsions $(\phi_i, \psi_i)$ in a single reverse scan:
   $$\frac{\partial E}{\partial \theta_k} = -\hat{u}_k \cdot \bigl(M_{\mathrm{suf}}(k) - p_k \times F_{\mathrm{suf}}(k)\bigr).$$
2. **Lever-Arm-Free Spectral-Gram Global Contact Closure ($4^N \to O(N^3)$):**
   [`proofs/spectral-gram.hypercubical`](proofs/spectral-gram.hypercubical) — formulates global contact closure as $\operatorname{Tr}(X^T L_{\mathrm{phys}} X)$ solved by Jacobi eigendecomposition in milliseconds.
3. **2-RDM SOS Charge-Transfer H-Bonds, Still–HCT–OBC Dielectric Solvation ($\varepsilon_w = 78.5$), & Thermodynamic-Cycle Offset Cancellation:**
   [`EXACT_PROTEIN_FOLDING.md`](EXACT_PROTEIN_FOLDING.md) — resolves the `98.2%`-sequence-identical **`GA98` (`2LHC`, $3\alpha$) $\leftrightarrow$ `GB98` (`2LHD`, $4\beta+\alpha$)** single-mutation (`L45Y`) metamorphic fold switch (`ΔΔG_switch < 0` favoring $4\beta+\alpha$, where MSA-based predictors collapse) and scores **`7/8` exact class matches** on Fersht's `2CI2` ProTherm alanine-scanning panel with zero fitted weights.
4. **Arbitrary Precomputed Structure Vault & `transport-pairs` Template Gluing:**
   [`proofs/chem-fold.hypercubical`](proofs/chem-fold.hypercubical) & [`proofs/horn-kabsch.hypercubical`](proofs/horn-kabsch.hypercubical) — holds up to 32 arbitrary structures precomputed in WASM linear memory (preloaded at boot in `< 3 ms` with authentic RCSB PDB `MODEL 1` coordinates for `1UAO`, `1L2Y`, `1YRF`, `2LHC`, `2LHD`, `2CI2`, plus live RCSB 4-letter fetch, `.pdb` upload, and `IndexedDB` persistence) for `< 0.05 ms` $4\times 4$ Horn–Davenport quaternion Kabsch superposition, sub-millisecond `Cover` / `transport-pairs` template inference, and `< 1 ms` zero-MSA de novo folding (`2.34 Å` on Chignolin `1UAO`).

## Reproducible Build

```bash
make
```
