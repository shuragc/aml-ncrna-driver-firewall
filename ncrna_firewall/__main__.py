"""Command-line interface for the Seven-Layer Confounding Firewall & PGPI toolkit.

Usage examples:
    python -m ncrna_firewall pgpi --expr expr.csv --coding coding.txt --ncrna ncrna.txt --out pgpi.csv
    python -m ncrna_firewall audit --expr expr.csv --target NPM1 --ncrna ncrna.txt --coding coding.txt --cov-f3 f3.csv --cov-f4 f4.csv --out audit.csv
    python -m ncrna_firewall proteome --rna rna.csv --prot prot.csv --target NPM1 --ncrna ncrna.txt --out f7.csv
"""

from __future__ import annotations

import argparse
from pathlib import Path
import pandas as pd

from .firewall import audit_proteome_decoupling, compute_pgpi, run_firewall_bulk_audit


def _load_matrix(path: str) -> pd.DataFrame:
    p = Path(path)
    if p.suffix.lower() == ".parquet":
        return pd.read_parquet(p)
    sep = "\t" if p.suffix.lower() in (".tsv", ".txt") else ","
    return pd.read_csv(p, sep=sep, index_col=0)


def _load_gene_list(path: str) -> list[str]:
    p = Path(path)
    if p.suffix.lower() in (".csv", ".tsv"):
        sep = "\t" if p.suffix.lower() == ".tsv" else ","
        df = pd.read_csv(p, sep=sep)
        return df.iloc[:, 0].dropna().astype(str).tolist()
    return [line.strip() for line in p.read_text(encoding="utf-8").splitlines() if line.strip()]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="ncrna_firewall",
        description="Seven-Layer Multi-Omics Confounding Firewall and Pan-Gene Promiscuity Index (PGPI) CLI",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    # Subcommand 1: PGPI
    p_pgpi = sub.add_parser("pgpi", help="Compute Pan-Gene Promiscuity Index (PGPI) for candidate ncRNAs")
    p_pgpi.add_argument("--expr", required=True, help="Genes x samples matrix (.csv/.tsv/.parquet)")
    p_pgpi.add_argument("--coding", required=True, help="Text/CSV file listing protein-coding genes")
    p_pgpi.add_argument("--ncrna", required=True, help="Text/CSV file listing candidate ncRNAs")
    p_pgpi.add_argument("--rho", type=float, default=0.4, help="Absolute Spearman threshold (default: 0.4)")
    p_pgpi.add_argument("--out", required=True, help="Output CSV path")

    # Subcommand 2: Bulk Firewall Audit (F1-F4 + optional PGPI)
    p_aud = sub.add_parser("audit", help="Run bulk Layers F1-F4 confounding firewall for a target gene")
    p_aud.add_argument("--expr", required=True, help="Genes x samples matrix (.csv/.tsv/.parquet)")
    p_aud.add_argument("--target", required=True, help="Target driver mRNA gene symbol")
    p_aud.add_argument("--ncrna", required=True, help="Text/CSV file listing candidate ncRNAs")
    p_aud.add_argument("--coding", default=None, help="Optional protein-coding gene list for PGPI screening")
    p_aud.add_argument("--pgpi-ref", default=None, help="Optional pan-cohort expression matrix for PGPI reference")
    p_aud.add_argument("--biotypes", default=None, help="Optional 2-col CSV (gene,biotype) for Layer F1")
    p_aud.add_argument("--cov-f3", default=None, help="Optional samples x covariates CSV for Layer F3")
    p_aud.add_argument("--cov-f4", default=None, help="Optional samples x covariates CSV for Layer F4")
    p_aud.add_argument("--rho-cutoff", type=float, default=0.25, help="Layer F2 |rho| cutoff (default: 0.25)")
    p_aud.add_argument("--fdr-cutoff", type=float, default=0.05, help="BH FDR cutoff (default: 0.05)")
    p_aud.add_argument("--out", required=True, help="Output CSV path")

    # Subcommand 3: Layer F7 Proteome Decoupling
    p_prot = sub.add_parser("proteome", help="Run Layer F7 quantitative proteome decoupling audit")
    p_prot.add_argument("--rna", required=True, help="Genes x samples RNA matrix (.csv/.tsv/.parquet)")
    p_prot.add_argument("--prot", required=True, help="Genes x samples protein matrix (.csv/.tsv/.parquet)")
    p_prot.add_argument("--target", required=True, help="Target driver gene symbol")
    p_prot.add_argument("--ncrna", required=True, help="Text/CSV file listing candidate ncRNAs")
    p_prot.add_argument("--out", required=True, help="Output CSV path")

    args = parser.parse_args(argv)

    if args.command == "pgpi":
        expr = _load_matrix(args.expr)
        res = compute_pgpi(
            expr_df=expr,
            coding_genes=_load_gene_list(args.coding),
            ncrna_genes=_load_gene_list(args.ncrna),
            rho_threshold=args.rho,
        )
        res.to_csv(args.out, index=False)
        print(f"[ncrna_firewall pgpi] Scored {len(res)} ncRNAs -> {args.out}")
        return 0

    if args.command == "audit":
        expr = _load_matrix(args.expr)
        biotype_map = None
        if args.biotypes:
            bdf = pd.read_csv(args.biotypes)
            biotype_map = dict(zip(bdf.iloc[:, 0].astype(str), bdf.iloc[:, 1].astype(str)))
        cov3 = _load_matrix(args.cov_f3) if args.cov_f3 else None
        cov4 = _load_matrix(args.cov_f4) if args.cov_f4 else None
        coding = _load_gene_list(args.coding) if args.coding else None
        pgpi_ref = _load_matrix(args.pgpi_ref) if args.pgpi_ref else None
        res = run_firewall_bulk_audit(
            expr_df=expr,
            target_gene=args.target,
            ncrna_genes=_load_gene_list(args.ncrna),
            coding_genes=coding,
            pgpi_reference_expr_df=pgpi_ref,
            biotype_map=biotype_map,
            covariates_f3=cov3,
            covariates_f4=cov4,
            rho_cutoff=args.rho_cutoff,
            fdr_cutoff=args.fdr_cutoff,
        )
        res.to_csv(args.out, index=False)
        print(
            f"[ncrna_firewall audit] Target={args.target} | Tested={len(res)} | "
            f"F1_pseudo={int(res['is_f1_pseudogene'].sum())} | F2={int(res['pass_f2'].sum())} | "
            f"F3={int(res['pass_f3'].sum())} | F4={int(res['pass_f4'].sum())} -> {args.out}"
        )
        return 0

    if args.command == "proteome":
        res = audit_proteome_decoupling(
            rna_df=_load_matrix(args.rna),
            prot_df=_load_matrix(args.prot),
            target_gene=args.target,
            ncrna_genes=_load_gene_list(args.ncrna),
        )
        res.to_csv(args.out, index=False)
        print(f"[ncrna_firewall proteome] Audited {len(res)} ncRNAs for {args.target} -> {args.out}")
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
