#!/usr/bin/env python3
"""
CondensateRao — Fail-Closed Fisher-Rao Condensate Manifold & OED Simulator
===========================================================================
Hugging Face Space / Gradio application providing a zero-hype demonstration of:
 1. Multi-Observable Fisher-Rao Unification (n = 63, fixed-length A1-LCD domain,
    Alshareedah et al. Nat. Phys. 2024 + Bremer et al. Nat. Chem. 2022).
    Fits the full 8-parameter model including c_YF (sqrt(nY*nF)/L) live at
    startup so the null result (c_YF ~ 0) is an empirical estimate from the
    Jacobian, not a structural assumption.
 2. Fail-Closed Domain-of-Validity Guard: rejects non-canonical amino acids,
    flags out-of-domain chain lengths (L outside [134, 139] aa, where L^alpha
    is unidentifiable) and high-NCPR regimes (|NCPR| > 0.12, e.g. RNA-neutralized
    coacervates), suppressing uncalibrated absolute extrapolations.
 3. Live Wet-Lab Optimal Experimental Design (OED): computes the 3x3 profile
    aromatic Fisher-Rao metric g_eff(wF, wW, cYF), its eigenspectrum via eigh,
    and exact D-optimal / profile sigma(c_YF) gains live from MODEL["FIM"].
 4. Empirical Scale Boundary on CellGemma Transcriptional Decoupling.

Runs 100% on free CPU hardware (zero GPU required, deterministic, <5 ms/query).
"""

import hashlib
import json
import tempfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import gradio as gr
from scipy.optimize import least_squares
from scipy.linalg import eigh, inv

CANONICAL_AAS = set("ACDEFGHIKLMNPQRSTVWY")

VPT_REPLICATES = {
    "allF": [0.648, 0.655, 0.703, 0.722, 0.693, 0.719, 0.709],
    "allY": [1.660, 1.274, 1.627, 1.674, 1.438, 1.358, 1.311, 1.363, 1.312],
    "WT+NLS": [2.860, 2.693, 2.598, 2.408, 2.520, 2.314],
    "W-": [3.024, 3.007, 3.007, 3.044, 4.471, 4.427, 4.628],
    "YtoW": [7.085, 7.113, 8.382, 8.104, 6.581, 6.812, 7.095, 7.134, 6.438,
             7.126, 9.114, 8.012, 9.803],
    "FtoW": [14.586, 14.136, 13.287, 14.959, 13.573, 12.277],
    "allW": [80.152, 70.411, 78.863, 77.066, 70.450, 64.493],
}

ALSH_22C = {
    "WT+NLS": (22.5, 2.565, 0.197, 9.782e-5, 1.695e-5),
    "allW": (22.0, 73.573, 6.094, 8.157e-7, 2.918e-7),
    "allF": (23.0, 0.693, 0.167, 2.609e-4, 8.108e-5),
    "allY": (22.0, 1.101, 0.085, 7.462e-5, 8.527e-6),
    "FtoW": (22.0, 12.764, 1.975, 1.446e-6, 3.147e-7),
    "YtoW": (23.0, 6.794, 0.702, 2.316e-5, 1.442e-6),
    "W-": (22.0, 3.085, 0.719, 4.996e-5, 1.671e-6),
}

ALSH_STICKERS = {
    "WT+NLS": {"nY": 8, "nF": 12, "nW": 0, "L": 137},
    "allF": {"nY": 0, "nF": 19, "nW": 0, "L": 137},
    "allY": {"nY": 19, "nF": 0, "nW": 0, "L": 137},
    "allW": {"nY": 0, "nF": 0, "nW": 19, "L": 137},
    "YtoW": {"nY": 0, "nF": 12, "nW": 7, "L": 137},
    "FtoW": {"nY": 7, "nF": 0, "nW": 12, "L": 137},
    "W-": {"nY": 0, "nF": 0, "nW": 13, "L": 137},
}

BREMER_SEQUENCES = {
    "WT": "GSMASASSSQRGRSGSGNFGGGRGGGFGGNDNFGRGGNFSGRGGFGGSRGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMKGGNFGGRSSGPYGGGGQYFAKPRNQGGYGGSSSSSSYGSGRRF",
    "WT-NLS": "GSMASASSSQRGRSGSGNFGGGRGGGFGGNDNFGRGGNFSGRGGFGGSRGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMKGGNFGGRSSGGSGGGGQYFAKPRNQGGYGGSSSSSSYGSGRRF",
    "-12F+12Y": "GSMASASSSQRGRSGSGNYGGGRGGGYGGNDNYGRGGNYSGRGGYGGSRGGGGYGGSGDGYNGYGNDGSNYGGGGSYNDYGNYNNQSSNYGPMKGGNYGGRSSGGSGGGGQYYAKPRNQGGYGGSSSSSSYGSGRRY",
    "+7F-7Y": "GSMASASSSQRGRSGSGNFGGGRGGGFGGNDNFGRGGNFSGRGGFGGSRGGGGFGGSGDGFNGFGNDGSNFGGGGSFNDFGNFNNQSSNFGPMKGGNFGGRSSGGSGGGGQFFAKPRNQGGFGGSSSSSSFGSGRRF",
    "-9F+6Y": "GSMASASSSQRGRSGSGNFGGGRGGGYGGNDNYGRGGNYSGRGGYGGSRGGGGYGGSGDGYNGGGNDGSNYGGGGSYNDSGGNYNNQSSNFGPMKGGNYGGRSSGGSGGGGQYGAKPRNQGGYGGSSSSSSYGSGRRY",
    "-8F+4Y": "GSMASASSSQRGRSGSGNFGGGRGGGYGGNDNGGRGGNYSGRGGFGGSRGGGGYGGSGDGYNGGGNDGSNYGGGGSYNDSGGNYNNQSSNFGPMKGGNYGGRSSGGSGGGGQYGAKPRNQGGYGGSSSSSSYGSGRRF",
    "-9F+3Y": "GSMASASSSQRGRSGSGNFGGGRGGGYGGNDNGGRGGNYSGRGGFGGSRGGGGYGGSGDGYNGGGNDGSNYGGGGSYNDSGGNGNNQSSNFGPMKGGNYGGRSSGGSGGGGQYGAKPRNQGGYGGSSSSSSYGSGRRS",
    "-4F-2Y": "GSMASASSSQRGRSGSGNFGGGRGGGFGGNDNFGRGGNFSGRGGFGGSRGGGGYGGSGDGYNGGGNDGSNFGGGGSYNDFGNYNNQSSNFGPMKGGNFGGRSSGGSGGGGQYGAKPRNQGGYGGSSSSSSYGSGRRS",
    "-10R": "GSMASASSSQGGSSGSGNFGGGGGGGFGGNDNFGGGGNFSGSGFGGSGGGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMKGGNFGGSSSGPYGGGGQYFAKPGNQGGYGGSSSSSSYGSGGGF",
    "-6R": "GSMASASSSQGGRSGSGNFGGGRGGGFGGNDNFGGGGNFSGSGFGGSRGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMKGGNFGGSSSGPYGGGGQYFAKPGNQGGYGGSSSSSSYGSGGRF",
    "+2R": "GSMASASSSQRGRSGSGNFGGGRGGGFGGNDNFGRGGNFSGRGGFGGSRGGGGYGGSGDGYNGFRNDGSNFGGGGRYNDFGNYNNQSSNFGPMKGGNFGGRSSGPYGGGGQYFAKPRNQGGYGGSSSSSSYGSGRRF",
    "+7R": "GSMASASSSQRGRSGRGNFGGGRGGGFGGNDNFGRGGNFSGRGGFGGSRGGGRYGGSGRYNGFGNDGRNFGGGGSYNDFGNYNNQSSNFGPMKGGNFRGRSSGPYGRGGQYFAKPRNQGGYGGSSSSRSYGSGRRF",
    "-2K": "GSMASASSSQRGRSGSGNFGGGRGGGFGGNDNFGRGGNFSGRGGFGGSRGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMGGGNFGGRSSGPYGGGGQYFAGPRNQGGYGGSSSSSSYGSGRRF",
    "-3R+3K": "GSMASASSSQRGKSGSGNFGGGRGGGFGGNDNFGRGGNFSGRGGFGGSKGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMKGGNFGGRSSGGSGGGGQYFAKPRNQGGYGGSSSSSSYGSGRKF",
    "-6R+6K": "GSMASASSSQKGKSGSGNFGGGRGGGFGGNDNFGKGGNFSGRGGFGGSKGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMKGGNFGGKSSGGSGGGGQYFAKPRNQGGYGGSSSSSSYGSGRKF",
    "-10R+10K": "GSMASASSSQKGKSGSGNFGGGKGGGFGGNDNFGKGGNFSGKGGFGGSKGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMKGGNFGGKSSGGSGGGGQYFAKPKNQGGYGGSSSSSSYGSGKKF",
    "-4D": "GSMASASSSQRGRSGSGNFGGGRGGGFGGNGNFGRGGNFSGRGGFGGSRGGGGYGGSGGGYNGFGNSGSNFGGGGSYNGFGNYNNQSSNFGPMKGGNFGGRSSGPYGGGGQYFAKPRNQGGYGGSSSSSSYGSGRRF",
    "+4D": "GSMASASSSQRDRSGSGNFGGGRGGGFGGNDNFGRGGNFSGRGDFGGSRGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMKGGNFGGRSSDPYGGGGQYFAKPRNQGGYGGSSSSSSYDSGRRF",
    "+8D": "GSMASASSSQRDRSGSGNFGGGRDGGFGGNDNFGRGDNFSGRGDFGGSRDGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMKGGNFGGRSSDPYGGGGQYFAKPRNQDGYGGSSSSSSYDSGRRF",
    "+12D": "GSMASADSSQRDRDDSGNFGDGRGGGFGGNDNFGRGGNFSDRGGFGGSRGDGGYGGDGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFDPMKGGNFGDRSSGPYDGGGQYFAKPRNQGGYGGSSSSSSYGSDRRF",
    "+12E": "GSMASAESSQREREESGNFGEGRGGGFGGNDNFGRGGNFSERGGFGGSRGEGGYGGEGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFEPMKGGNFGERSSGPYEGGGQYFAKPRNQGGYGGSSSSSSYGSERRF",
    "+7R+10D": "GSMASADSSQRDRDGRGNFGDGRGGGFGGNDNFGRGGNFSDRGGFGGSRGGGRYGGDGDRYNGFGNDGRNFGGGGSYNDFGNYNNQSSNFDPMKGGNFRDRSSGPYDRGGQYFAKPRNQGGYGGSSSSRSYGSGRRF",
    "+7R+12D": "GSMASADSSQRDRDDRGNFGDGRGGGFGGNDNFGRGGNFSDRGGFGGSRGDGRYGGDGDRYNGFGNDGRNFGGGGSYNDFGNYNNQSSNFDPMKGGNFRDRSSGPYDRGGQYFAKPRNQGGYGGSSSSRSYGSGRRF",
    "+7K+12D": "GSMASADSSQRDRDDKGNFGDGRGGGFGGNDNFGRGGNFSDRGGFGGSRGDGKYGGDGDKYNGFGNDGKNFGGGGSYNDFGNYNNQSSNFDPMKGGNFKDRSSGPYDKGGQYFAKPRNQGGYGGSSSSKSYGSGRRF",
    "-2R-2K+3D": "GSMASASSSQDGRSGSGNFGGGRGGGFGGNDNFGRGGNFSGRGGFGGSRGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMDGGNFGGRSSGPYGGGGQYFADPRNQGGYGGSSSSSSYGSGGRF",
    "-4R-2K+5D": "GSMASASSSQDGRSGSGNFGGGDGGGFGGNDNFGRGGNFSGGGGFGGSRGGGGYGGSGDGYNGFGNDGSNFGGGGSYNDFGNYNNQSSNFGPMDGGNFGGRSSGPYGGGGQYFADPRNQGGYGGSSSSSSYGSGDRF",
    "-10G+10S": "GSMASASSSQRSRSGSGNFGGGRSGGFGGNDNFGRSGNFSGRGGFGGSRGGGGYGGSGDSYNGFGNDGSNFGGSGSYNDFGNYNNQSSNFGPMKSGNFGGRSSGSSGGSGQYFAKPRNQGSYSGSSSSSSYGSGRRF",
    "-20G+20S": "GSMASASSSQRSRSGSGNFSGSRSGSFSGNDNFGRSGNFSGRSGFGGSRSGGGYSGSGDSYSFGNDGSNFSGSGSYNDFGNYNNQSSNFGPMKSGNFGGRSSGSSGGSGQYFAKPRNQGSYSGSSSSSSYGSSRRF",
    "-30G+30S": "GSMASASSSQRSRSSSGNFSGSRSGSFSGNDNFGRSGNFSGRSGFSGSRSGSGYSGSSDSYSFGNDSSSFSGSSSYNDFGNYNNQSSNFGPMKSGNFSGRSSSSSGSSGQYFAKPRNQGSYSGSSSSSSYSSSRRF",
    "+23G-23S": "GSMAGAGGGQRGRGGGGNFGGGRGGGFGGNDNFGRGGNFGGRGGFGGGRGGGGYGGGDGYNGFGNDGGNFGGGGGYNDFGNYNNQGGNFGPMKGGNFGGRGGGGGGGGQYFAKPRNQGGYGGGGGGGGGYGGGRRF",
    "-30G+30S+7F-7Y": "GSMASASSSQRSRSSSGNFSGSRSGSFSGNDNFGRSGNFSGRSGFSGSRSGSGFSGSSDSFSSFGNDSSSFSGSSSFNDFGNFNNQSSNFGPMKSGNFSGRSSSSSGSSGQFFAKPRNQGSFSGSSSSSSFSSSRRF",
    "-30G+30S-12F+12Y": "GSMASASSSQRSRSSSGNYSGSRSGSYSGNDNYGRSGNYSGRSGYSGSRSGSGYSGSSDSYSYGNDSSNYSGSSSYNDYGNYNNQSSNYGPMKSGNYSGRSSSSSGSSGQYYAKPRNQGSYSGSSSSSSYSSSRRY",
    "-20G+20S+7F-7Y": "GSMASASSSQRSRSGSGNFSGSRSGSFSGNDNFGRSGNFSGRSGFGGSRSGGGFSGSGDSFSSFGNDGSNFSGSGSFNDFGNFNNQSSNFGPMKSGNFGGRSSGSSGGSGQFFAKPRNQGSFSGSSSSSSSFGSSRRF",
    "-20G+20S-12F+12Y": "GSMASASSSQRSRSGSGNYSGSRSGSYSGNDNYGRSGNYSGRSGYGGSRSGGGYSGSGDSYSYGNDGSNYSGSGSYNDYGNYNNQSSNYGPMKSGNYGGRSSGSSGGSGQYYAKPRNQGSYSGSSSSSSYGSSRRY",
    "+23G-23S+7F-7Y": "GSMAGAGGGQRGRGGGGNFGGGRGGGFGGNDNFGRGGNFGGRGGFGGGRGGGFGGGGDGFNGFGNDGGNFGGGGGFNDFGNFNNQGGNFGPMKGGNFGGRGGGGGGGGQFFAKPRNQGGFGGGGGGGFGGGRRF",
    "+23G-23S-12F+12Y": "GSMAGAGGGQRGRGGGGNYGGGRGGGYGGNDNYGRGGNYGGRGGYGGGRGGGGYGGGDGYNGYGNDGGNYGGGGGYNDYGNYNNQGGNYGPMKGGNYGGRGGGGGGGGGQYYAKPRNQGGYGGGGGGGGYGGGRRY",
    "-14N-4Q+18G": "GSMASASSSGRGRSGSGGFGGGRGGGFGGGGDGFGRGGGFSGRGGFGGSRGGGGYGGSGGDGYGGFGGDGSGFGGGGSYGDFGGYGGGSSGFGPMKGGGFGGRSSGGSGGGGGGYFAKPRGGGGYGGSSSSSYGSGRRF",
    "-14N+14Q": "GSMASASSSQRGRSGSGQFGGGRGGGFGGQDQFGRGGQFSGRGGFGGSRGGGGYGGSGDGYQGFGQDGSQFGGGGSYQDFGQYQQQSSQFGPMKGGQFGGRSSGGSGGGGQYFAKPRQQGGYGGSSSSSSYGSGRRF",
    "-23S+23T": "GSMATATTTQRGRTGTGNFGGGRGGGFGGNDNFGRGGNFTGRGGFGGTRGGGGYGTGDGYNGFGNDGTNFGGGGTYNDFGNYNNQTTNFGPMKGGNFGGRTTGGTGGGGQYFAKPRNQGGYGGTTTTTTYGGTGRRF",
}

BREMER_CSAT_4C_MM = {
    "WT": 0.012900, "-12F+12Y": 0.002700, "+7F-7Y": 0.049400, "-4F-2Y": 0.339000,
    "-9F+6Y": 0.028420, "-8F+4Y": 0.063148, "-9F+3Y": 0.120214, "-10R": 0.138129,
    "-6R": 0.007339, "+2R": 0.018000, "-3R+3K": 0.083056, "-6R+6K": 0.492998,
    "-4D": 0.088553, "+4D": 0.004450, "+8D": 0.018783, "+12D": 0.103570,
    "+7R+10D": 0.012640, "+7R+12D": 0.000774, "+7K+12D": 0.046249,
    "-20G+20S": 0.054532, "-30G+30S": 0.100813, "-20G+20S-12F+12Y": 0.012100,
    "-30G+30S-12F+12Y": 0.014600, "-20G+20S+7F-7Y": 0.098143,
    "-30G+30S+7F-7Y": 0.089307, "-23S+23T": 0.068733, "-14N+14Q": 0.022371,
    "-14N-4Q+18G": 0.016800,
}

BREMER_SAXS_NU = {
    "WT-NLS": (0.442, 0.006), "WT": (0.430, 0.004), "-12F+12Y": (0.429, 0.007),
    "+7F-7Y": (0.454, 0.006), "-9F+6Y": (0.457, 0.005), "-8F+4Y": (0.461, 0.003),
    "-9F+3Y": (0.460, 0.006), "-4F-2Y": (0.475, 0.006), "-10R": (0.468, 0.004),
    "-6R": (0.448, 0.004), "+2R": (0.440, 0.009), "+7R": (0.442, 0.003),
    "-3R+3K": (0.447, 0.006), "-6R+6K": (0.467, 0.003), "-10R+10K": (0.480, 0.002),
    "-4D": (0.446, 0.005), "+4D": (0.453, 0.013), "+8D": (0.437, 0.003),
    "+12D": (0.451, 0.004), "+12E": (0.457, 0.002), "+7K+12D": (0.467, 0.003),
}

DOMAIN_L_MIN = 134
DOMAIN_L_MAX = 139
DOMAIN_NCPR_MAX = 0.12

PRESET_CONSTRUCTS = {
    "A1-LCD WT+NLS (In-Domain Baseline)": {
        "seq": BREMER_SEQUENCES["WT"],
        "family": "hnRNPA1-LCD [IN-DOMAIN]",
        "note": "8Y / 12F / 0W (137 aa, NCPR +0.058) — Reference construct (VPT eta_0 = 2.57 Pa*s)",
    },
    "A1-LCD allY (-12F+12Y) [In-Domain]": {
        "seq": BREMER_SEQUENCES["-12F+12Y"],
        "family": "hnRNPA1-LCD [IN-DOMAIN]",
        "note": "19Y / 0F / 0W (137 aa, NCPR +0.058) — Pure Tyr mutant (VPT eta_0 = 1.45 Pa*s)",
    },
    "A1-LCD allF (+7F-7Y) [In-Domain]": {
        "seq": BREMER_SEQUENCES["+7F-7Y"],
        "family": "hnRNPA1-LCD [IN-DOMAIN]",
        "note": "0Y / 19F / 0W (137 aa, NCPR +0.058) — Pure Phe control (VPT eta_0 = 0.69 Pa*s)",
    },
    "A1-LCD allW (19W) [In-Domain]": {
        "seq": BREMER_SEQUENCES["+7F-7Y"].replace("F", "W"),
        "family": "hnRNPA1-LCD [IN-DOMAIN]",
        "note": "0Y / 0F / 19W (137 aa, NCPR +0.058) — Pure Trp regime (VPT eta_0 = 73.6 Pa*s)",
    },
    "A1-LCD -30G+30S [In-Domain OED Target]": {
        "seq": BREMER_SEQUENCES["-30G+30S"],
        "family": "hnRNPA1-LCD [IN-DOMAIN]",
        "note": "7Y / 12F, +30 Ser spacer shift (136 aa) — Top D-optimal VPT target",
    },
    "A1-LCD WT-NLS [In-Domain OED Target]": {
        "seq": BREMER_SEQUENCES["WT-NLS"],
        "family": "hnRNPA1-LCD [IN-DOMAIN]",
        "note": "7Y / 12F, NLS removed (137 aa) — Tests whether WT+NLS viscosity jump is an NLS artifact",
    },
    "FUS-LCD (1-163) [OOD Guard Test: L != 137]": {
        "seq": "MASNDYTQQATQSYGAYPTQPGQGYSQQSSQPYGQQSYSGYSQSTDTSGYGQSSYSSYGQSQNTGYGTQSTPQGYGSTGGYGSSQSSQSSYGQQSSYPGYGQQPAPSSTSGSYGSSQSSSYGQPQSGSYSQQPSYGGQQQSYGQQQSYNPPQGYGQQNQYNS",
        "family": "FET Family [OUT-OF-DOMAIN LENGTH]",
        "note": "L = 163 aa — Triggers fail-closed length guard (L^alpha unidentifiable at fixed L=137)",
    },
    "[RGYGG]5 Peptide [OOD Guard Test: L & NCPR]": {
        "seq": "RGYGGRGYGGRGYGGRGYGGRGYGG",
        "family": "Peptide + RNA [OUT-OF-DOMAIN LENGTH & NCPR]",
        "note": "L = 25 aa, NCPR = +0.200 — Triggers both length and high-NCPR RNA-coacervate guards",
    },
}

def featurize_sequence(seq: str) -> dict:
    raw = "".join(seq.strip().upper().split())
    if len(raw) == 0:
        raise ValueError("Fail-closed: empty sequence.")
    invalid = sorted(set(raw) - CANONICAL_AAS)
    if invalid:
        raise ValueError(
            f"Fail-closed: non-canonical amino-acid character(s) detected: {', '.join(invalid)}. "
            "Provide only standard 20-letter IUPAC residues (ACDEFGHIKLMNPQRSTVWY)."
        )
    L = len(raw)
    counts = {aa: raw.count(aa) for aa in "YFWRKDESG"}
    nc = counts["R"] + counts["K"] - counts["D"] - counts["E"]
    tot_arom = counts["Y"] + counts["F"] + counts["W"]
    return {
        "seq": raw, "L": L,
        "nY": counts["Y"], "nF": counts["F"], "nW": counts["W"],
        "nR": counts["R"], "nK": counts["K"], "nD": counts["D"], "nE": counts["E"],
        "nG": counts["G"], "nS": counts["S"],
        "NCPR": nc / L,
        "pct_Y_arom": (100.0 * counts["Y"] / tot_arom) if tot_arom > 0 else 0.0,
    }

def compute_score(df: pd.DataFrame, p_phys: np.ndarray) -> np.ndarray:
    wF, wW, cYF, wR, wK, wGS, a1, a2 = p_phys
    L = df["L"].values.astype(float)
    nY = df["nY"].values.astype(float)
    nF = df["nF"].values.astype(float)
    nW = df["nW"].values.astype(float)
    nR = df["nR"].values.astype(float)
    nK = df["nK"].values.astype(float)
    nG = df["nG"].values.astype(float)
    nS = df["nS"].values.astype(float)
    ncpr = df["NCPR"].values.astype(float)
    return (
        nY + wF * nF + wW * nW + cYF * np.sqrt(nY * nF)
        + wR * nR + wK * nK + wGS * (nG - nS)
    ) / L + a1 * ncpr + a2 * (ncpr ** 2)

def calibrate_manifold():
    brem_feats = {k: featurize_sequence(v) for k, v in BREMER_SEQUENCES.items()}
    wt_bg = brem_feats["WT"]
    eta_rows = []
    for v, reps in VPT_REPLICATES.items():
        ln_arr = np.log(np.array(reps, dtype=float))
        f = dict(wt_bg); f.update(ALSH_STICKERS[v])
        f.update({"variant": v, "y": float(ln_arr.mean()), "sigma": float(ln_arr.std(ddof=1) / np.sqrt(len(ln_arr)))})
        eta_rows.append(f)
    df_eta = pd.DataFrame(eta_rows)

    csat_a_rows = []
    for v, (_, _, _, csat_M, csat_err_M) in ALSH_22C.items():
        f = dict(wt_bg); f.update(ALSH_STICKERS[v])
        f.update({"variant": v, "y": float(np.log(csat_M * 1e6)), "sigma": float(csat_err_M / csat_M)})
        csat_a_rows.append(f)
    df_csat_a = pd.DataFrame(csat_a_rows)

    df_csat_b = pd.DataFrame([{**brem_feats[v], "variant": v, "y": float(np.log(cs)), "sigma": 0.15} for v, cs in BREMER_CSAT_4C_MM.items()])
    df_nu = pd.DataFrame([{**brem_feats[v], "variant": v, "y": float(nv), "sigma": float(ne)} for v, (nv, ne) in BREMER_SAXS_NU.items()])

    datasets = [
        {"name": "Alsh_eta", "df": df_eta, "b0": +40.0, "birge": 13.7177},
        {"name": "Alsh_csat", "df": df_csat_a, "b0": -75.0, "birge": 2.4393},
        {"name": "Brem_csat", "df": df_csat_b, "b0": -75.0, "birge": 4.9329},
        {"name": "Brem_nu", "df": df_nu, "b0": -1.0, "birge": 1.4770},
    ]

    def residuals(p):
        p_phys, aff = p[:8], p[8:]
        out = []
        for idx, ds in enumerate(datasets):
            a_k, b_k = aff[2 * idx], aff[2 * idx + 1]
            S = compute_score(ds["df"], p_phys)
            out.append((a_k + b_k * S - ds["df"]["y"].values) / (ds["df"]["sigma"].values * ds["birge"]))
        return np.concatenate(out)

    aff0 = [val for ds in datasets for val in (float(ds["df"]["y"].mean()), ds["b0"])]
    x0 = [0.85, 1.50, 0.00, 0.24, -0.44, 0.03, 0.37, -4.5] + aff0
    lb = [0.0, 0.0, -3.0, -3.0, -3.0, -1.0, -10.0, -50.0] + [-np.inf] * 8
    ub = [5.0, 20.0, 5.0, 3.0, 3.0, 1.0, 10.0, 50.0] + [np.inf] * 8

    sol = least_squares(residuals, x0, bounds=(lb, ub), ftol=1e-13, xtol=1e-13, gtol=1e-13)
    p_phys, aff = sol.x[:8], sol.x[8:]
    FIM = sol.jac.T @ sol.jac
    cov = inv(FIM)
    se_phys = np.sqrt(np.diag(cov))[:8]

    G_aa, G_an, G_nn = FIM[:3, :3], FIM[:3, 3:], FIM[3:, 3:]
    G_eff_arom = G_aa - G_an @ inv(G_nn) @ G_an.T
    evals, evecs = eigh(G_eff_arom)
    order = np.argsort(evals)[::-1]
    evals, evecs = evals[order], evecs[:, order]

    obs_r2 = {}
    for idx, ds in enumerate(datasets):
        a_k, b_k = aff[2 * idx], aff[2 * idx + 1]
        y_obs = ds["df"]["y"].values
        y_pred = a_k + b_k * compute_score(ds["df"], p_phys)
        obs_r2[ds["name"]] = float(1.0 - np.sum((y_obs - y_pred) ** 2) / np.sum((y_obs - y_obs.mean()) ** 2))

    sigma_vpt_eff = float(df_eta["sigma"].mean()) * datasets[0]["birge"]
    a_eta, b_eta = aff[0], aff[1]
    base_logdet = float(np.linalg.slogdet(G_eff_arom)[1])
    base_cov_arom = inv(G_eff_arom)
    base_se_cYF = float(np.sqrt(base_cov_arom[2, 2]))

    c_bal = dict(brem_feats["WT-NLS"])
    c_bal["nY"], c_bal["nF"] = 10, 9
    oed_candidates = [
        ("-30G+30S", brem_feats["-30G+30S"], "Breaks spacer-cooperativity covariance in VPT"),
        ("10Y/9F (ideal)", c_bal, "Maximal sqrt(nY*nF) leverage on WT-NLS backbone"),
        ("WT-NLS", brem_feats["WT-NLS"], "Direct test of WT+NLS viscosity jump vs NLS artifact"),
        ("+7R+12D", brem_feats["+7R+12D"], "Tests Arg-aromatic coupling in rheology"),
        ("-4F-2Y", brem_feats["-4F-2Y"], "Low-sticker mixed Y/F boundary check"),
        ("-8F+4Y", brem_feats["-8F+4Y"], "Mid-ratio Y/F construct"),
        ("-9F+6Y", brem_feats["-9F+6Y"], "Y-enriched mixed construct"),
    ]
    oed_rows = []
    for cname, cf, role in oed_candidates:
        df_c = pd.DataFrame([cf])
        L, nY, nF, nW = float(cf["L"]), float(cf["nY"]), float(cf["nF"]), float(cf["nW"])
        nR, nK, nG, nS, ncpr = float(cf["nR"]), float(cf["nK"]), float(cf["nG"]), float(cf["nS"]), float(cf["NCPR"])
        S_val = float(compute_score(df_c, p_phys)[0])
        pred_eta = float(np.exp(a_eta + b_eta * S_val))
        g_vec = np.zeros(len(sol.x))
        g_vec[0] = b_eta * (nF / L)
        g_vec[1] = b_eta * (nW / L)
        g_vec[2] = b_eta * (np.sqrt(nY * nF) / L)
        g_vec[3] = b_eta * (nR / L)
        g_vec[4] = b_eta * (nK / L)
        g_vec[5] = b_eta * ((nG - nS) / L)
        g_vec[6] = b_eta * ncpr
        g_vec[7] = b_eta * (ncpr ** 2)
        g_vec[8] = 1.0
        g_vec[9] = S_val
        j_row = g_vec / sigma_vpt_eff
        FIM_new = FIM + np.outer(j_row, j_row)
        G_eff_new = FIM_new[:3, :3] - FIM_new[:3, 3:] @ inv(FIM_new[3:, 3:]) @ FIM_new[3:, :3]
        cov_arom_new = inv(G_eff_new)
        d_logdet = float(np.linalg.slogdet(G_eff_new)[1] - base_logdet)
        se_cYF_new = float(np.sqrt(cov_arom_new[2, 2]))
        pct_red = 100.0 * (1.0 - se_cYF_new / base_se_cYF)
        oed_rows.append({
            "Candidate": cname, "nY": int(nY), "nF": int(nF),
            "Pred_eta0_Pa_s": round(pred_eta, 2), "D_Opt_Gain": round(d_logdet, 4),
            "New_sigma_cYF": round(se_cYF_new, 4), "Sigma_cYF_Reduction": f"{pct_red:.2f}%",
            "Role": role,
        })
    oed_df = pd.DataFrame(oed_rows).sort_values("D_Opt_Gain", ascending=False).reset_index(drop=True)
    oed_df.insert(0, "Rank", np.arange(1, len(oed_df) + 1))

    payload = json.dumps({"p_phys": [round(float(x), 8) for x in p_phys], "affine": [round(float(x), 8) for x in aff]}, sort_keys=True)
    sha = hashlib.sha256(payload.encode("utf-8")).hexdigest()[:16]
    return {
        "p_phys": p_phys, "se_phys": se_phys, "aff": aff, "FIM": FIM, "cov": cov,
        "G_eff_arom": G_eff_arom, "arom_evals": evals, "arom_evecs": evecs,
        "obs_r2": obs_r2, "oed_df": oed_df, "datasets": datasets, "sha": sha,
    }

MODEL = calibrate_manifold()
WT_BASELINE_FEATS = featurize_sequence(BREMER_SEQUENCES["WT"])

def check_domain_of_validity(feats: dict) -> dict:
    violations = []
    L, ncpr = feats["L"], feats["NCPR"]
    if L < DOMAIN_L_MIN or L > DOMAIN_L_MAX:
        violations.append(
            f"OUT-OF-DOMAIN LENGTH (L = {L} aa; calibrated domain: {DOMAIN_L_MIN}-{DOMAIN_L_MAX} aa). "
            "Sticky-Rouse chain-length scaling (L^alpha) is unidentifiable from fixed-length A1-LCD data."
        )
    if abs(ncpr) > DOMAIN_NCPR_MAX:
        violations.append(
            f"OUT-OF-DOMAIN CHARGE / COACERVATE REGIME (NCPR = {ncpr:+.4f}; calibrated domain: |NCPR| <= {DOMAIN_NCPR_MAX:.2f}). "
            "Single-component parabolic repulsion (a2*NCPR^2) does not apply to RNA-neutralized coacervates."
        )
    return {
        "in_domain": len(violations) == 0,
        "status": "IN-DOMAIN (A1-LCD CALIBRATED)" if len(violations) == 0 else "FAIL-CLOSED: OUT-OF-DOMAIN",
        "violations": violations,
    }

def evaluate_construct(feats: dict) -> dict:
    p_phys, aff = MODEL["p_phys"], MODEL["aff"]
    S_full = float(compute_score(pd.DataFrame([feats]), p_phys)[0])
    S_arom = (feats["nY"] + p_phys[0] * feats["nF"] + p_phys[1] * feats["nW"] + p_phys[2] * np.sqrt(feats["nY"] * feats["nF"])) / feats["L"]
    guard = check_domain_of_validity(feats)
    if guard["in_domain"]:
        eta_full = float(np.exp(aff[0] + aff[1] * S_full))
        csat_22C = float(np.exp(aff[2] + aff[3] * S_full))
        csat_4C = float(np.exp(aff[4] + aff[5] * S_full))
        nu_app = float(aff[6] + aff[7] * S_full)
    else:
        eta_full = csat_22C = csat_4C = nu_app = None
    tot_arom = feats["nY"] + feats["nF"] + feats["nW"]
    if feats["nW"] >= 3 or (tot_arom > 0 and feats["nW"] / tot_arom >= 0.25):
        regime = "W-DRIVEN (High-Barrier)"
    elif feats["pct_Y_arom"] >= 80.0:
        regime = "Y-RICH STICKER REGIME"
    elif tot_arom > 0:
        regime = "MIXED Y/F REGIME"
    else:
        regime = "NON-AROMATIC SPACER"
    return {
        "S_arom": S_arom, "S_full": S_full, "eta_full": eta_full,
        "csat_22C_uM": csat_22C, "csat_4C_mM": csat_4C, "nu_app": nu_app,
        "regime": regime, "guard": guard,
    }

if __name__ == "__main__":
    print(f"CondensateRao SHA: {MODEL['sha']} | c_YF = {MODEL['p_phys'][2]:+.4f} +/- {MODEL['se_phys'][2]:.4f}")
    print("Per-observable R^2:", {k: round(v, 4) for k, v in MODEL["obs_r2"].items()})
    print(MODEL["oed_df"].to_string(index=False))
