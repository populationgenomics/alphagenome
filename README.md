```markdown
# cpg-flow-pipeline-template
A template repository to use as a base for CPG workflows using the cpg-flow pipeline framework

## Purpose

When migrating workflows from production-pipelines, this template respository structure can be used to start with a
sensible directory structure, and some suggested conventions for naming and placement of files.

```commandline
src
├── workflow_name
│   ├── __init__.py
│   ├── config_template.toml
│   ├── jobs
│   │   └── LogicForAStage.py
│   ├── main.py
│   ├── stages.py
│   ├── scripts/
│   │   ├── alphagenome_var_score_and_plot.py
│   │   ├── filter_mt_to_vars_of_interest.py
│   │   ├── generate_bedgraphs.py
│   │   └── sashimi_sep_plots.py
│   └── utils.py
```

`workflow_name` occurs in a number of places ([pyproject.toml](pyproject.toml), [src](src), and the workflow name in the
template config file). It is intended that you remove this generic placeholder name, and replace it with the name of
your workflow.

`stages.py` contains Stages in the workflow, with the actual logic imported from files in `jobs`.

`stages.py` also links to the Pipeline Naming Conventions document, containing a number of recommendations for naming
Stages and other elements of the workflow.

`config_template.toml` is a template, indicating the settings which are mandatory for the pipeline to run. In
production-pipelines, many of these settings were satisfied by the cpg-workflows or per-workflow default TOML files. If
a pipeline is being migrated from production-pipelines, the previous default config TOML would be a better substitute.

## Scripts

The `scripts/` directory contains standalone analysis scripts for genomic variant analysis using AlphaGenome:

### `filter_mt_to_vars_of_interest.py`
Filters variants from Hail MatrixTables based on various criteria to identify variants of interest for downstream analysis.

### `alphagenome_var_score_and_plot.py`- Archived Deprecated Development Version
Comprehensive variant analysis script that:
- Loads variants from TSV files
- Scores variants using AlphaGenome's splice site prediction models
- Generates publication-quality plots showing reference vs. alternate splice effects
- Creates PDF reports with significance summaries
- Supports multiple tissue ontologies and configurable significance thresholds

### `alphagenome bedgraph plotter.py`
Advanced track generation tool that creates genome browser-compatible visualization files:
- Generates BedGraph tracks for RNA-seq, splice sites, and splice site usage data
- Creates BED12 format files for splice junction visualization (sashimi plots)
- Supports reference, alternate, and delta (difference) track types
- Handles indel realignment for coordinate consistency
- Organizes output by variant or track type with proper directory structure
- Memory-efficient async processing for large variant sets

### `sashimi_sep_plots.py` Archived Deprecated Development Version
Specialized visualization script for splice junction analysis:
- Creates strand-specific sashimi plots showing splice junction changes
- Merges multiple plot strands into single images per variant
- Generates comprehensive PDF reports with junction visualization
- Focuses specifically on splice junction predictions from AlphaGenome




All scripts support cloud storage paths and include proper error handling for genomic data analysis workflows.
```
