"""
Variant MatrixTable filtering utility.

Reads a seqr_loader-format Hail MatrixTable and applies a series of configurable
filters to retain rare variants of interest within user-specified genes and
functional consequence classes. Outputs a deduplicated, minimal TSV describing
each retained variant.

Filtering steps (in order):
1. Optional gene filter: keep rows whose transcript consequence gene IDs
   intersect user-provided ENSG list (`alphagenome_params.genes`).
2. Callset allele frequency filter: keep variants with info.AF[0] <
   `alphagenome_params.callset_af` (default 0.01).
3. Population (gnomAD) allele frequency filter: keep variants whose gnomAD AF <
   `alphagenome_params.pop_af` (default 0.001).
4. Variant QC: compute `variant_qc` and enforce mean GQ >
   `alphagenome_params.gq_threshold` (default 35).
5. Consequence filtering: explode transcript consequences and optionally retain
   rows where any VEP consequence term is in
   `alphagenome_params.consequences` (empty => no filtering).
6. Row-level projection & deduplication on CHROM, POS, REF, ALT, ANNOTATIONS.

Assumptions:
- `mt.geneIds` exists (array/set of gene IDs per variant).
- `mt.info.AF` is an array-like with allele frequency at index 0.
- `mt.gnomad_genomes.AF` holds population AF (scalar).
- `mt.vep.transcript_consequences` follows standard VEP JSON structure.

CLI:
    python filter_mt_to_vars_of_interest.py -i input.mt --out output.tsv

Potential extensions (not implemented):
- Interval-based filtering
- Additional genotype quality or depth filters
"""

from argparse import ArgumentParser

import hail as hl
from cpg_utils import config
from cpg_utils.hail_batch import init_batch

# Default threshold / parameter fallbacks (overridden by config if present)
POP_AF = 0.001
CALLSET_AF = 0.01
GQ_THRESHOLD = 35
CSQ: list[str] = []  # Empty => no consequence filtering unless provided

# Retrieve gene list once at module import (empty list if not configured)
gene_list = config.config_retrieve(['alphagenome_params', 'genes'], [])


def filter_to_gene_ids(
    mt: hl.MatrixTable,
    gene_ids: set[str],
) -> hl.MatrixTable:
    """
    Filter MatrixTable rows to those whose transcript consequences include
    at least one gene ID from the provided collection.

    Parameters
    ----------
    mt : hl.MatrixTable
        Input MatrixTable containing a row field `geneIds` (array / set of ENSG IDs).
    gene_ids : set[str]
        Set of ENSG identifiers to retain.

    Returns
    -------
    hl.MatrixTable
        Filtered MatrixTable restricted to variants with any overlapping gene ID.
    """
    # turn the python set of Strings into a Hail Set Expression
    hl_gene_set = hl.set(gene_ids)

    # return rows where at least one of the query gene IDs is in the row annotation
    return mt.filter_rows(hl.len(hl_gene_set.intersection(mt.geneIds)) > 0)


def main(
    mt_path: str,
    output_path: str,
):
    """
    Execute the filtering workflow and export a deduplicated TSV.

    Parameters
    ----------
    mt_path : str
        Path to input Hail MatrixTable (.mt).
    output_path : str
        Destination TSV path (will be overwritten). Use .tsv suffix for clarity.

    Raises
    ------
    FileNotFoundError
        If the input MatrixTable path is invalid.
    """
    # Load MatrixTable
    mt = hl.read_matrix_table(mt_path)
    # Step 1: Optional gene filtering
    if gene_list:
        mt = filter_to_gene_ids(mt, gene_list)
    else:
        print('No gene IDs provided')

    # Filter for rare variants within the callset
    filtered_mt = mt.filter_rows(
        mt.info.AF[0] < config.config_retrieve(['alphagenome_params', 'callset_af'], CALLSET_AF)
    )

    # Filter for rare variants in gnomAD
    filtered_mt = filtered_mt.filter_rows(
        config.config_retrieve(['alphagenome_params', 'pop_af'], POP_AF) > filtered_mt.gnomad_genomes.AF
    )

    filtered_mt = hl.variant_qc(filtered_mt)

    filtered_mt_gq = filtered_mt.filter_rows(
        filtered_mt.variant_qc.gq_stats.mean
        > config.config_retrieve(['alphagenome_params', 'gq_threshold'], GQ_THRESHOLD)
    )
    # Explode transcript consequences for consequence-based filtering
    exploded = filtered_mt_gq.explode_rows(filtered_mt_gq.vep.transcript_consequences)

    if config.config_retrieve(['alphagenome_params', 'consequences'], CSQ):
        interesting_consequences = hl.set(config.config_retrieve(['alphagenome_params', 'consequences'], CSQ))
        results = exploded.filter_rows(
            exploded.vep.transcript_consequences.consequence_terms.any(
                lambda term: interesting_consequences.contains(term)
            )
        )
    else:
        results = exploded

    # only need the rows
    results = results.rows()

    selected = results.annotate(
        CHROM=results.locus.contig,
        POS=results.locus.position,
        REF=results.alleles[0],
        ALT=results.alleles[1],
        ANNOTATIONS=hl.delimit(results.vep.transcript_consequences.consequence_terms),
    )

    deduped = selected.key_by('CHROM', 'POS', 'REF', 'ALT', 'ANNOTATIONS').select().distinct()

    # Export as TSV (Hail chooses separator based on file extension)
    deduped.export(output_path)


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('-i', help='Path to the input MatrixTable', required=True)
    parser.add_argument(
        '--out',
        help='Full prefix for MT/VCF name\n("output" will become output.vcf.bgz or output.mt)',
        required=True,
    )

    args = parser.parse_args()

    # Initialize Hail batch / context (uses project configuration)
    init_batch()

    main(
        mt_path=args.i,
        output_path=args.out,
    )
