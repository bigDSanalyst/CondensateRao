# CondensateRao — Fail-Closed Fisher-Rao Mesoscale Condensate Manifold & OED

**Author:** Nicholas Clifford Maino III ([ORCID: 0009-0007-6650-5879](https://orcid.org/0009-0007-6650-5879) · GitHub: `bigDSanalyst`)  
**Calibration SHA:** `180fb8f51c11562a` · **License:** Apache 2.0 · **Hardware:** 100% deterministic CPU (`< 5 ms/query`)

---

## Why This Exists: The Mesoscale Blind Spot Between AlphaFold and CellGemma

Foundation models for cellular biology currently operate at two separated scales:
1. **Molecular Structure & Signaling (`AlphaFold 3`, `AlphaFold Kinome`):** Resolves 3D folded protein complexes and serine/threonine kinase phosphorylation wiring, but disordered low-complexity domains (LCDs) lack a single static fold and phosphorylation maps do not predict bulk droplet viscoelasticity.
2. **Whole-Cell Transcriptomics (`CellGemma` / `google/cellgemma-e4b`):** Predicts differential mRNA responses (`+GENE` / `-GENE` cell sentences) across ~20,000 genes, but LCD mutations or post-translational modifications can drive liquid-to-gel aging and pathological fibrillization **without altering steady-state transcript abundance**, and unconstrained generative models lack physical domain refusal.

**CondensateRao** bridges that intermediate mesoscale layer on the `hnRNPA1-LCD` backbone ($n = 63$ experimental measurements across Alshareedah *Nat. Phys.* 2024 and Bremer *Nat. Chem.* 2022) with **strict fail-closed domain-of-validity guards**.

---

## Key Empirical Results (Live-Fitted at Startup)

- **Joint Multi-Observable Collapse ($n = 63$, pooled within-observable $R^2 = 0.7993$):**
  - $22\,^\circ\text{C}$ Zero-Shear Viscosity $\ln \eta_0$: $R^2 = 0.927$
  - $22\,^\circ\text{C}$ Coexistence $c_{\text{sat}}$: $R^2 = 0.960$
  - $4\,^\circ\text{C}$ Coexistence $c_{\text{sat}}$: $R^2 = 0.684$
  - Single-Chain SAXS Scaling Exponent $\nu_{\text{app}}$: $R^2 = 0.717$
- **Empirical Null Result on Y/F Sticker Cooperativity:**
  - Fitting $c_{YF}$ (multiplying $\sqrt{n_Y n_F}/L$) directly from the joint Jacobian yields **$c_{YF} = -0.0086 \pm 0.0483$**, confirming additive $\pi\text{--}\pi$ aromatic energetics within $0.18\sigma$ via both Schur-complement Fisher information ($\kappa = \lambda_1/\lambda_3 = 7.5$, softest mode $96.6\%$ aligned with $c_{YF}$) and exact warm-started nonlinear profile likelihood $\Delta\chi^2(c_{YF})$.
- **Live D-Optimal Wet-Lab Experimental Design (OED):**
  - Top VPT target: **`-30G+30S`** ($7\text{Y}/12\text{F}$, predicted $\eta_0 = 0.64\text{ Pa}\cdot\text{s}$), yielding $\Delta\log\det G_{\text{eff}} = +0.1362$ and reducing $\sigma(c_{YF})$ by **$6.27\%$** by breaking spacer–cooperativity covariance.
- **Scale Decoupling Benchmark vs. `CellGemma`:**
  - Querying `CellGemma` on K562 CRISPRi knockdowns (`FUS`, `EWSR1`, `TAF15`, `HNRNPA1`) demonstrates a clean null result: whole-cell gene-expression vectors are dominated by cell-type-specific stress, ribosomal, histone, and nucleolar pathways rather than local aromatic sticker purity.

---

## Fail-Closed Domain-of-Validity Guards

Rather than emitting uncalibrated extrapolations outside its training regime, `CondensateRao` refuses predictions fail-closed when:
1. **Chain Length Outside $L \in [134, 139]\text{ aa}$:** Sticky-Rouse chain-length scaling ($\eta_0 \propto L^\alpha e^{bS}$) is mathematically unidentifiable at fixed `A1-LCD` length (e.g., blocks `FUS-LCD 1-163` at $L = 163\text{ aa}$).
2. **Net Charge Outside $|\text{NCPR}| \le 0.12$:** Single-component parabolic repulsion ($a_2\,\text{NCPR}^2$) does not apply to RNA-neutralized heterotypic coacervates (e.g., blocks `[RGYGG]5` at $\text{NCPR} = +0.200$).
3. **Non-Canonical Residues:** Any non-IUPAC character triggers an immediate validation refusal.

---

## Quickstart

```bash
pip install -r requirements.txt
python condensaterao.py
```
