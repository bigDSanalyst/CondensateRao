# DeepMind Virtual Cell / CellGemma Outreach Brief

## Target Authors (`CellGemma` — bioRxiv `10.64898/2026.12.02.770332` / DeepMind Technical Report, Dec 1, 2026)
- **Co-First Authors:** Eric Wang (Google DeepMind), Parsa Mahmoudieh (Google DeepMind)
- **Senior / Supervising Leads:** Shekoofeh Azizi (Senior Staff Research Scientist & Research Lead, Google DeepMind), Daniel J. Baker (University of Pennsylvania), Joelle Barral (Senior Director of Research & Engineering, Google DeepMind)
- **Official Collaboration Intake:** Google DeepMind *CellGemma* partner form (linked in the Dec 1, 2026 Google DeepMind blog announcement)

---

## Concise Technical Note / Email Copy (Ready to Paste)

**Subject:** Mesoscale Biophysical Scale Boundary & Fail-Closed Condensate Bridge for CellGemma (`hnRNPA1-LCD` / FET Family)

Dear Eric, Parsa, Shekoofeh, and Daniel,

Congratulations on the *CellGemma* release and technical report (`10.64898/2026.12.02.770332`). In line with your invitation to benchmark *CellGemma* on held-out perturbation screens and map where transcriptional prediction meets adjacent physical layers, I tested *CellGemma* on K562 CRISPRi knockdowns across the FET / hnRNP low-complexity domain family (`FUS`, `EWSR1`, `TAF15`, `HNRNPA1`) alongside a calibrated mesoscale soft-matter model (**CondensateRao**).

**Key Findings:**
1. **Clean Scale-Decoupling Boundary:** *CellGemma*'s differential gene-sentence responses across FET/hnRNP knockdowns are governed by cell-type-specific ribosomal, histone, nucleolar, and stress pathways rather than local $\pi\text{--}\pi$ aromatic sticker grammar (`Y/F/W`). Conversely, LCD sequence mutations and post-translational modifications can drive liquid-to-gel aging and pathological viscoelastic shifts ($\eta_0$, $c_{\text{sat}}$, $\nu_{\text{app}}$) without altering steady-state mRNA abundance.
2. **Calibrated Mesoscale Bridge ($n = 63$, deterministic CPU, `< 5 ms/query`):** Fitting an 8-parameter Fisher–Rao order parameter jointly across $22\,^\circ\text{C}$ VPT viscosity ($R^2 = 0.927$), $22\,^\circ\text{C}$/$4\,^\circ\text{C}$ coexistence $c_{\text{sat}}$ ($R^2 = 0.960$ / $0.684$), and SAXS compaction $\nu_{\text{app}}$ ($R^2 = 0.717$) on `hnRNPA1-LCD` (Alshareedah *Nat. Phys.* 2024; Bremer *Nat. Chem.* 2022) establishes an empirical null result for Y/F cooperativity ($c_{YF} = -0.0086 \pm 0.0483$, confirmed by exact profile likelihood $\Delta\chi^2$) and ranks wet-lab VPT targets via Schur-complement D-optimality (`-30G+30S`, $\Delta\log\det G_{\text{eff}} = +0.1362$).
3. **Fail-Closed Domain-of-Validity Guards:** Unlike unconstrained generative outputs, the module explicitly refuses out-of-domain chain lengths ($L \notin [134, 139]\text{ aa}$, where sticky-Rouse $L^\alpha$ is unidentifiable) and high-NCPR RNA coacervate regimes ($|\text{NCPR}| > 0.12$).

I have packaged the open-source Apache 2.0 code, reproducible calibration suite, and technical note on GitHub and Zenodo (DOI / Repo link: `[INSERT YOUR ZENODO DOI & GITHUB URL]`). I would welcome the opportunity to share this module as a mesoscale biophysical benchmark/plug-in for the Virtual Cell ecosystem.

Best regards,  
**Nicholas Clifford Maino III**  
Melbourne, Victoria, Australia  
ORCID: `0009-0007-6650-5879` · GitHub: `https://github.com/bigDSanalyst`
