"""Core vectorized statistical engine for the Seven-Layer Confounding Firewall & PGPI."""

from __future__ import annotations

import re
from typing import Iterable, Mapping, Optional, Sequence

import numpy as np
import pandas as pd
from scipy import stats

PSEUDOGENE_REGEX = re.compile(r"^[A-Z0-9-]+P\d+$")


def benjamini_hochberg(pvals: Sequence[float]) -> np.ndarray:
    """Compute Benjamini-Hochberg FDR q-values preserving NaN positions."""
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return q
    pv = p[ok]
    m = len(pv)
    order = np.argsort(pv)
    ranked = pv[order]
    raw_q = ranked * m / np.arange(1, m + 1)
    monotone_q = np.minimum.accumulate(raw_q[::-1])[::-1].clip(max=1.0)
    out = np.empty_like(pv)
    out[order] = monotone_q
    q[ok] = out
    return q


def flag_pseudogenes(
    genes: Iterable[str],
    biotype_map: Optional[Mapping[str, str]] = None,
) -> pd.DataFrame:
    """Layer F1: Identify annotated pseudogenes and cross-mapping *P<digits> homologs."""
    rows = []
    for g in genes:
        gs = str(g)
        bt = str(biotype_map.get(gs, "")) if biotype_map is not None else ""
        is_bt_pseudo = "pseudogene" in bt.lower()
        is_name_pseudo = bool(PSEUDOGENE_REGEX.match(gs))
        rows.append(
            {
                "gene": gs,
                "biotype": bt,
                "is_pseudogene_biotype": is_bt_pseudo,
                "is_pseudogene_symbol": is_name_pseudo,
                "is_f1_pseudogene": is_bt_pseudo or is_name_pseudo,
            }
        )
    return pd.DataFrame(rows)


def _rank_rows(mat: np.ndarray) -> np.ndarray:
    """Row-wise average-tie ranking for vectorized Spearman correlations."""
    ranked = np.apply_along_axis(stats.rankdata, 1, mat)
    ranked = ranked - ranked.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(ranked, axis=1, keepdims=True)
    norms[norms == 0] = np.nan
    return ranked / norms


def compute_pgpi(
    expr_df: pd.DataFrame,
    coding_genes: Sequence[str],
    ncrna_genes: Sequence[str],
    rho_threshold: float = 0.4,
    specific_cutoff: float = 5.0,
    promiscuous_cutoff: float = 15.0,
) -> pd.DataFrame:
    """Layer F2: Compute Pan-Gene Promiscuity Index (PGPI).

    Parameters
    ----------
    expr_df : DataFrame (genes x samples)
        Normalized expression matrix (e.g., log2[CPM+1] or log2[TPM+1]).
    coding_genes : sequence of str
        Reference protein-coding gene universe present in ``expr_df``.
    ncrna_genes : sequence of str
        Candidate ncRNA symbols to score.
    rho_threshold : float, default 0.4
        Absolute Spearman correlation threshold defining genome-wide co-variation.
    specific_cutoff : float, default 5.0
        PGPI (%) threshold below which an ncRNA is classified as ``Specific``.
    promiscuous_cutoff : float, default 15.0
        PGPI (%) threshold at or above which an ncRNA is flagged as ``Promiscuous``.

    Returns
    -------
    DataFrame with columns ``gene``, ``n_coding_tested``, ``n_coding_cor``,
    ``pgpi_pct``, ``median_abs_rho``, and ``pgpi_class``.
    """
    coding_idx = [g for g in coding_genes if g in expr_df.index]
    ncrna_idx = [g for g in ncrna_genes if g in expr_df.index]
    if not coding_idx or not ncrna_idx:
        raise ValueError("No overlapping coding_genes or ncrna_genes found in expr_df.")

    # Restrict to complete samples without NaN across selected genes
    sub_cod = expr_df.loc[coding_idx].to_numpy(dtype=float)
    sub_nc = expr_df.loc[ncrna_idx].to_numpy(dtype=float)
    valid_cod = np.isfinite(sub_cod).all(axis=1) & (sub_cod.std(axis=1) > 0)
    valid_nc = np.isfinite(sub_nc).all(axis=1) & (sub_nc.std(axis=1) > 0)

    coding_idx = [g for g, ok in zip(coding_idx, valid_cod) if ok]
    ncrna_idx = [g for g, ok in zip(ncrna_idx, valid_nc) if ok]
    sub_cod = sub_cod[valid_cod]
    sub_nc = sub_nc[valid_nc]

    cod_z = _rank_rows(sub_cod)
    nc_z = _rank_rows(sub_nc)

    # Vectorized correlation matrix: (n_ncrna x n_coding)
    cor_mat = np.abs(nc_z @ cod_z.T)
    n_cod = cor_mat.shape[1]
    n_hits = (cor_mat >= rho_threshold).sum(axis=1)
    pgpi_pct = 100.0 * n_hits / n_cod
    med_abs = np.median(cor_mat, axis=1)

    classes = np.where(
        pgpi_pct < specific_cutoff,
        "Specific",
        np.where(pgpi_pct < promiscuous_cutoff, "Moderate", "Promiscuous"),
    )
    out = pd.DataFrame(
        {
            "gene": ncrna_idx,
            "n_coding_tested": n_cod,
            "n_coding_cor": n_hits.astype(int),
            "pgpi_pct": np.round(pgpi_pct, 4),
            "median_abs_rho": np.round(med_abs, 4),
            "pgpi_class": classes,
        }
    ).sort_values("pgpi_pct", ascending=False)
    return out.reset_index(drop=True)


def _vectorized_partial_spearman(
    x_mat: np.ndarray,
    y_vec: np.ndarray,
    cov_mat: Optional[np.ndarray] = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact Spearman (or rank-residualized partial Spearman) rho and two-sided P."""
    n_samples = len(y_vec)
    rx = np.apply_along_axis(stats.rankdata, 1, x_mat)
    ry = stats.rankdata(y_vec)

    if cov_mat is not None and cov_mat.shape[1] > 0:
        rc = np.apply_along_axis(stats.rankdata, 0, cov_mat)
        design = np.column_stack([np.ones(n_samples), rc])
        # OLS projection residualization: R = I - Q Q^T
        q, _ = np.linalg.qr(design)
        ry = ry - q @ (q.T @ ry)
        rx = rx - (rx @ q) @ q.T
        df_resid = n_samples - design.shape[1] - 1
    else:
        ry = ry - ry.mean()
        rx = rx - rx.mean(axis=1, keepdims=True)
        df_resid = n_samples - 2

    y_norm = np.linalg.norm(ry)
    x_norms = np.linalg.norm(rx, axis=1)
    denom = x_norms * y_norm
    rho = np.where(denom > 0, (rx @ ry) / denom, np.nan)
    rho = np.clip(rho, -0.9999999, 0.9999999)

    if df_resid <= 1:
        return rho, np.full_like(rho, np.nan)
    t_stat = rho * np.sqrt(df_resid / (1.0 - rho**2))
    pval = 2.0 * stats.t.sf(np.abs(t_stat), df=df_resid)
    return rho, pval


def run_firewall_bulk_audit(
    expr_df: pd.DataFrame,
    target_gene: str,
    ncrna_genes: Sequence[str],
    coding_genes: Optional[Sequence[str]] = None,
    pgpi_reference_expr_df: Optional[pd.DataFrame] = None,
    biotype_map: Optional[Mapping[str, str]] = None,
    covariates_f3: Optional[pd.DataFrame] = None,
    covariates_f4: Optional[pd.DataFrame] = None,
    rho_cutoff: float = 0.25,
    fdr_cutoff: float = 0.05,
    pgpi_rho_threshold: float = 0.4,
    pgpi_max_pct: float = 15.0,
) -> pd.DataFrame:
    """Run bulk Layers F1-F4 plus optional PGPI screening for one target gene.

    Parameters
    ----------
    expr_df : DataFrame (genes x samples)
        Normalized expression matrix within the target molecular subtype.
    target_gene : str
        Driver/target mRNA symbol present in ``expr_df``.
    ncrna_genes : sequence of str
        Candidate ncRNA symbols to audit.
    coding_genes : sequence of str, optional
        Protein-coding gene universe for PGPI computation. If provided, PGPI is merged.
    biotype_map : mapping, optional
        Gene-to-biotype mapping for Layer F1 pseudogene exclusion.
    covariates_f3 : DataFrame (samples x covariates), optional
        Cell-state, purity, and genomic covariates for Layer F3 partial correlations.
    covariates_f4 : DataFrame (samples x covariates), optional
        Master transcriptional programs (e.g., MYC/E2F/ribosome) added on top of F3 for Layer F4.
    """
    if target_gene not in expr_df.index:
        raise KeyError(f"target_gene '{target_gene}' not found in expr_df.")

    samples = list(expr_df.columns)
    if covariates_f3 is not None:
        samples = [s for s in samples if s in covariates_f3.index and covariates_f3.loc[s].notna().all()]
    if covariates_f4 is not None:
        samples = [s for s in samples if s in covariates_f4.index and covariates_f4.loc[s].notna().all()]
    if len(samples) < 10:
        raise ValueError(f"Insufficient complete samples after covariate alignment: n={len(samples)}")

    sub_expr = expr_df[samples]
    cand = [g for g in ncrna_genes if g in sub_expr.index and g != target_gene]
    f1 = flag_pseudogenes(cand, biotype_map=biotype_map).set_index("gene")

    y_vec = sub_expr.loc[target_gene].to_numpy(dtype=float)
    x_mat = sub_expr.loc[cand].to_numpy(dtype=float)
    valid = np.isfinite(x_mat).all(axis=1) & (x_mat.std(axis=1) > 0)
    cand = [g for g, ok in zip(cand, valid) if ok]
    x_mat = x_mat[valid]

    rho_raw, p_raw = _vectorized_partial_spearman(x_mat, y_vec, cov_mat=None)
    res = pd.DataFrame(
        {
            "gene": cand,
            "target_gene": target_gene,
            "n_samples": len(samples),
            "is_f1_pseudogene": [bool(f1.loc[g, "is_f1_pseudogene"]) for g in cand],
            "rho_f2_raw": rho_raw,
            "p_f2_raw": p_raw,
        }
    )
    # Compute F2 FDR strictly among non-pseudogene ncRNAs
    non_pseudo = ~res["is_f1_pseudogene"].to_numpy()
    res["fdr_f2_raw"] = np.nan
    res.loc[non_pseudo, "fdr_f2_raw"] = benjamini_hochberg(res.loc[non_pseudo, "p_f2_raw"].to_numpy())
    res["pass_f2"] = non_pseudo & (res["fdr_f2_raw"] < fdr_cutoff) & (res["rho_f2_raw"].abs() >= rho_cutoff)

    # Layer F3
    if covariates_f3 is not None and covariates_f3.shape[1] > 0:
        c3 = covariates_f3.loc[samples].to_numpy(dtype=float)
        rho_f3, p_f3 = _vectorized_partial_spearman(x_mat, y_vec, cov_mat=c3)
        res["rho_f3_adj"] = rho_f3
        res["p_f3_adj"] = p_f3
        res["fdr_f3_adj"] = np.nan
        res.loc[non_pseudo, "fdr_f3_adj"] = benjamini_hochberg(res.loc[non_pseudo, "p_f3_adj"].to_numpy())
        res["pass_f3"] = (
            res["pass_f2"]
            & (res["fdr_f3_adj"] < fdr_cutoff)
            & (np.sign(res["rho_f3_adj"]) == np.sign(res["rho_f2_raw"]))
        )
    else:
        res["pass_f3"] = res["pass_f2"]

    # Layer F4 (F3 + F4 combined)
    if covariates_f4 is not None and covariates_f4.shape[1] > 0:
        c4_parts = [covariates_f4.loc[samples].to_numpy(dtype=float)]
        if covariates_f3 is not None and covariates_f3.shape[1] > 0:
            c4_parts.insert(0, covariates_f3.loc[samples].to_numpy(dtype=float))
        c4 = np.column_stack(c4_parts)
        rho_f4, p_f4 = _vectorized_partial_spearman(x_mat, y_vec, cov_mat=c4)
        res["rho_f4_adj"] = rho_f4
        res["p_f4_adj"] = p_f4
        res["fdr_f4_adj"] = np.nan
        res.loc[non_pseudo, "fdr_f4_adj"] = benjamini_hochberg(res.loc[non_pseudo, "p_f4_adj"].to_numpy())
        res["pass_f4"] = (
            res["pass_f3"]
            & (res["fdr_f4_adj"] < fdr_cutoff)
            & (np.sign(res["rho_f4_adj"]) == np.sign(res["rho_f2_raw"]))
        )
    else:
        res["pass_f4"] = res["pass_f3"]

    # Optional PGPI integration (uses full pan-cohort reference matrix when supplied)
    if coding_genes is not None:
        ref_mat = pgpi_reference_expr_df if pgpi_reference_expr_df is not None else sub_expr
        pgpi_df = compute_pgpi(
            expr_df=ref_mat,
            coding_genes=coding_genes,
            ncrna_genes=cand,
            rho_threshold=pgpi_rho_threshold,
        )
        res = res.merge(pgpi_df[["gene", "pgpi_pct", "pgpi_class"]], on="gene", how="left")
        res["pass_f4_and_pgpi"] = res["pass_f4"] & (res["pgpi_pct"] < pgpi_max_pct)

    return res.sort_values(["pass_f4", "rho_f2_raw"], ascending=[False, False], key=lambda s: s.abs() if s.name == "rho_f2_raw" else s).reset_index(drop=True)


def audit_proteome_decoupling(
    rna_df: pd.DataFrame,
    prot_df: pd.DataFrame,
    target_gene: str,
    ncrna_genes: Sequence[str],
) -> pd.DataFrame:
    """Layer F7: Compare ncRNA-to-target mRNA versus ncRNA-to-target protein coupling."""
    common_samples = [s for s in rna_df.columns if s in prot_df.columns]
    if target_gene not in rna_df.index or target_gene not in prot_df.index:
        raise KeyError(f"target_gene '{target_gene}' must exist in both rna_df and prot_df.")

    r_target = rna_df.loc[target_gene, common_samples].astype(float)
    p_target = prot_df.loc[target_gene, common_samples].astype(float)
    ok_self = r_target.notna() & p_target.notna()
    self_rho, self_p = stats.spearmanr(r_target[ok_self], p_target[ok_self])

    rows = []
    for g in ncrna_genes:
        if g not in rna_df.index:
            continue
        x = rna_df.loc[g, common_samples].astype(float)
        ok_m = x.notna() & r_target.notna()
        ok_p = x.notna() & p_target.notna()
        if ok_m.sum() < 10 or ok_p.sum() < 10:
            continue
        rm, pm = stats.spearmanr(x[ok_m], r_target[ok_m])
        rp, pp = stats.spearmanr(x[ok_p], p_target[ok_p])
        rows.append(
            {
                "ncrna": g,
                "target_gene": target_gene,
                "n_paired": int(ok_p.sum()),
                "self_mrna_prot_rho": float(self_rho),
                "self_mrna_prot_p": float(self_p),
                "rho_ncrna_to_mrna": float(rm),
                "p_ncrna_to_mrna": float(pm),
                "rho_ncrna_to_protein": float(rp),
                "p_ncrna_to_protein": float(pp),
                "attenuation_delta": float(abs(rm) - abs(rp)),
                "pass_f7_protein": bool((pp < 0.05) and (np.sign(rp) == np.sign(rm))),
            }
        )
    return pd.DataFrame(rows)
