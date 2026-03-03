# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This is a Shiny app for visualizing RNA-seq TPM (Transcripts Per Million) data from chordoma cell lines and patient-derived xenografts (PDXs). The primary use case is to identify cell lines with sufficient expression of target genes for downstream experimental analysis (e.g., FISH, immunofluorescence).

## Data Structure

- **Location**: `data/cell_line_tpm.RDS`
- **Format**: R data frame with columns:
  - `gene_name`: Gene symbol
  - `sample_id`: Cell line or PDX identifier
  - `sample_type`: Either "Cell Line" or "PDX"
  - `TPM`: Expression value in Transcripts Per Million
- **Size**: ~576 MB

## Key Visualization Patterns

The app should support two main visualization modes:

1. **Single gene across samples**: Plot expression of one gene across all cell lines/PDXs, allowing comparison of which samples express that gene
   - Uses boxplot with samples ordered by TPM
   - Log10 transform of TPM values for better visualization

2. **Multiple genes per sample**: Plot a set of genes within each sample, ordered by the sample's minimum expression across those genes
   - Purpose: Identify cell lines where ALL genes in a set have sufficient expression
   - Uses `reorder(sample_id, mean_TPM, min)` to order samples by minimum expression
   - Log10(TPM + 1) transform to handle zeros

## Development

- **Dependencies**: tidyverse (dplyr, ggplot2), shiny
- **Running examples**: `Rscript example_script.R` demonstrates the two core visualization patterns
- **Running Shiny app**:
  - From R console: `shiny::runApp()`
  - From command line: `R -e "shiny::runApp()"`

## App Structure

The Shiny app (`app.R`) has two tabs:

1. **Single Gene Analysis**
   - Input: Single gene name (text input)
   - Visualization: Bar plot showing median expression across replicates with SD error bars and individual replicate points
   - Samples ordered by median expression
   - Toggle to include/exclude PDXs (default: Cell Lines only)

2. **Multiple Gene Analysis**
   - Input: Multiple gene names (one per line in text area)
   - Visualization: Boxplot with individual points colored by gene
   - Samples ordered by minimum expression (critical for identifying cell lines where all genes are expressed)
   - Toggle to include/exclude PDXs (default: Cell Lines only)

Both visualizations use log10(TPM + 1) transformation for better display of expression values across dynamic ranges.
