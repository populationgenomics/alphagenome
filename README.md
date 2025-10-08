```markdown

## AlphaGenome variant scoring, track generation, and IGV embedding

This repository now includes a mini pipeline to:
1. Filter variants of interest.
2. Generate AlphaGenome prediction tracks (BedGraph + junction BED).
3. Embed tracks into self-contained `igv.js` HTML pages with an index.

### Scripts

| Purpose | Script |
| ------- | ------ |
| Filter Hail MatrixTable to rare variants | `src/alphaflow/scripts/filter_mt_to_vars_of_interest.py` |
| Generate BedGraph + junction BED tracks | `src/alphaflow/scripts/alphagenome_bedgraph_plotter_js.py` |
| Embed tracks into HTML (compressed) | `src/alphaflow/scripts/embedder.py` |
| Ontology → biosample name mapping | `src/ontology_to_biosample_mapping.json` |

### `filter_mt_to_vars_of_interest.py`
Filters variants from Hail MatrixTables based on various criteria to identify variants of interest for downstream analysis:
- Gene-based filtering using ENSG identifiers
- Callset and population allele frequency thresholds
- Variant quality control (mean GQ filtering)
- VEP consequence term filtering
- Outputs deduplicated TSV with CHROM, POS, REF, ALT columns

### `alphagenome_bedgraph_plotter_js.py`
Production-ready track generation tool that creates IGV.js-compatible visualization files:
- **Multi-track support**: RNA-seq, splice sites, splice site usage, and junction tracks
- **Track types**: Reference, alternate, and delta (difference) tracks for each data type
- **Advanced features**:
  - Indel realignment for coordinate consistency
  - Splice motif extraction with variant effects
  - Memory-efficient batch processing with multiprocessing
  - Cloud storage support (GCS, S3, Azure)
- **Output organization**: Hierarchical directory structure by variant and ontology
- **Pre-filtering**: Significance-based variant filtering to reduce processing overhead
- **Quality controls**: Proper error handling and progress tracking

### `alphagenome_var_score_and_plot.py`- Archived Deprecated Development Version
Comprehensive variant analysis script that:
- Loads variants from TSV files
- Scores variants using AlphaGenome's splice site prediction models
- Generates publication-quality plots showing reference vs. alternate splice effects
- Creates PDF reports with significance summaries
- Supports multiple tissue ontologies and configurable significance thresholds

### `alphagenome bedgraph plotter.py` - Archived Deprecated Development Version
Advanced track generation tool that creates genome browser-compatible visualization files:
- Generates BedGraph tracks for RNA-seq, splice sites, and splice site usage data
- Creates BED12 format files for splice junction visualization (sashimi plots)
- Supports reference, alternate, and delta (difference) track types
- Handles indel realignment for coordinate consistency
- Organizes output by variant or track type with proper directory structure
- Memory-efficient async processing for large variant sets

### `embedder.py`
Advanced track embedding utility that creates self-contained IGV.js HTML pages:
- **Compression**: Base64-encoded gzip compression of track data
- **Content normalization**:
  - BedGraph gap filling and coordinate optimization
  - Junction BED format standardization with motif preservation
- **File organization**: Groups tracks by variant and ontology terms
- **Output formats**:
  - Individual IGV.js HTML pages per variant/ontology combination
  - Master index.html with organized variant browser
- **Cloud integration**: Support for cloud storage paths and GCS browser links
- **Template system**: Configurable HTML templates for custom styling

### `sashimi_sep_plots.py` Archived Deprecated Development Version
Specialized visualization script for splice junction analysis:
- Creates strand-specific sashimi plots showing splice junction changes
- Merges multiple plot strands into single images per variant
- Generates comprehensive PDF reports with junction visualization
- Focuses specifically on splice junction predictions from AlphaGenome

### Archived Scripts (Deprecated Development Versions)

| Purpose | Script |
| ------- | ------ |
| Legacy variant scoring and plotting | `alphagenome_var_score_and_plot.py` |
| Legacy track generation | `alphagenome_bedgraph_plotter.py` |
| Splice junction visualization | `sashimi_sep_plots.py` |

### Workflow Integration

The scripts are designed to work together in a pipeline:

1. **Variant identification**: Use `filter_mt_to_vars_of_interest.py` to extract rare variants from population-scale datasets
2. **Track generation**: Process variants through `alphagenome_bedgraph_plotter_js.py` to create prediction tracks
3. **Visualization**: Use `embedder.py` to create portable HTML pages for sharing and analysis



All scripts support cloud storage paths and include proper error handling for genomic data analysis workflows.
```
