"""Reusable Seven-Layer Confounding Firewall and Pan-Gene Promiscuity Index (PGPI) toolkit.

Designed for systematic auditing of bulk-inferred ncRNA-to-target mRNA associations
across cancer transcriptomics, single-cell metacells, survival, and proteomics.
"""

from .firewall import (
    audit_proteome_decoupling,
    benjamini_hochberg,
    compute_pgpi,
    flag_pseudogenes,
    run_firewall_bulk_audit,
)

__version__ = "1.1.0"
__all__ = [
    "flag_pseudogenes",
    "compute_pgpi",
    "run_firewall_bulk_audit",
    "audit_proteome_decoupling",
    "benjamini_hochberg",
]
