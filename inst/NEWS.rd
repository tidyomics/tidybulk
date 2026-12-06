\name{NEWS}
\title{News for Package \pkg{tidybulk}}

\section{Changes in version 2.3.8}{
\itemize{
    \item \code{identify_abundant_per_category()} and \code{keep_abundant_per_category()} accept missing abundance values (NA, for example features not measured in every sample). The proportion in each category is taken over the samples where the feature is measured, and a category where it is measured in no sample does not count towards \code{minimum_category}. Previously a single NA made \code{.abundant} NA, and the CPM filter stopped with an error.
    \item Both functions gain \code{library_size}, the name of a \code{colData} column used as library size for the CPM filter (for example \code{effective_library_size} from \code{scale_abundance()}). The default, column sums ignoring NA, gives the same result as before on data without NA.
}}

\section{Changes in version 2.3.7}{
\itemize{
    \item Fix \code{scale_abundance()} so that when \code{abundance} names a non-default assay, the scaled values are computed from that assay rather than from the first assay in the object.
}}

\section{Changes in version 2.3.6}{
\itemize{
    \item \code{test_differential_expression()} gain \code{dispersion_trend = c("tagwise", "common")}. \code{"tagwise"} (the default) keeps each method's per-feature dispersion, so results are unchanged. \code{"common"} passes the backend's shared-dispersion argument, which is the faster choice when there are many samples: edgeR \code{estimateDisp(trend.method = "none", tagwise = FALSE)} for the likelihood-ratio and robust likelihood-ratio methods, \code{glmQLFit(abundance.trend = FALSE)} for quasi-likelihood, \code{eBayes(trend = FALSE)} and \code{treat(trend = FALSE)} for limma-voom, and \code{fitType = "mean"} for DESeq2.
}}

\section{Changes in version 2.3.5}{
\itemize{
    \item Fix edgeR methods in \code{test_differential_abundance()} so each supplied contrast is tested on its own. The full contrast matrix was previously passed to \code{glmQLFTest()}, \code{glmLRT()}, and \code{glmTreat()}, which repeated one joint test and returned the same fold change and p-value for every contrast.
}}

\section{Changes in version 2.3.3}{
\itemize{
    \item \code{scale_abundance()} now stores edgeR effective library size (\code{lib.size * norm.factors}) in \code{colData} as \code{effective_library_size}, alongside \code{TMM} and \code{multiplier}.
    \item For \code{glmmseq_lme4} and \code{glmmseq_glmmtmb}, pass \code{formula_dispersion} (a fixed-effects formula) to estimate tagwise dispersion with edgeR and plug it in, or omit it to let each gene estimate phi.
    \item Use \code{reformulas::nobars}/\code{findbars}/\code{subbars} instead of the deprecated \code{lme4} shims in the glmmSeq backend.
    \item Fix \code{aggregate_duplicates()} for SummarizedExperiment objects with \code{GRanges} row ranges on Bioconductor devel: convert ranges with \code{as.data.frame()} before \code{as_tibble()} to avoid broken S4Vectors List dispatch.
}}

\section{Changes in version 2.3.2}{
\itemize{
    \item \strong{BREAKING CHANGE:} \code{reduce_dimensions()} no longer accepts \code{.abundance} (a tidy-eval assay symbol). The assay must be given explicitly as a character string via \code{assay = "..."}, matching \code{assayNames(object)}. Omitting \code{assay} or passing an unknown assay name raises an error, so users must deliberately choose which abundance matrix to use (commonly a library-size scaled assay from \code{scale_abundance()}). Update all calls, tests, and vignettes that used \code{.abundance = counts} to \code{assay = "counts"} (or the appropriate assay name).
    \item Added \code{identify_abundant_per_category()} and \code{keep_abundant_per_category()} as category-aware alternatives to \code{identify_abundant()} and \code{keep_abundant()}. These functions evaluate abundance within each experimental group independently and retain features that are sufficiently expressed in at least one category, making it possible to preserve group-specific or condition-specific signals that would be lost by global abundance filtering. The grouping is specified via \code{formula_design} (e.g. \code{~dex}), and the minimum number of categories required is controlled by \code{minimum_category} (default 1).
    \item Replaced deprecated \code{edgeR::calcNormFactors()} with \code{edgeR::normLibSizes()} in scaling and differential abundance backends (requires edgeR >= 3.42.0).
}}

\section{Changes in version 1.2.0, Bioconductor 3.12 Release}{
\itemize{
    \item Make gene filtering functionality `identify_abundance` explicit, a warning will be given if this has not been performed before the majority of workflow steps (e.g. `test_differential_abundance`).
    \item Add Automatic bibliography `get_bibliography`.
    \item Add DESeq2 and limma-voom to the methods for `test_differential_abundance` (method="DESeq2").
    \item Add prefix to test_differential_abundance for multi-methods analyses.
    \item Add other cell-type signature to `deconvolve_cellularity`.
    \item Add differential cellularity analyses `test_differential_cellularity`.
    \item Add gene descrption annotation utility `describe_transcript`.
    \item Add `nest` functionality for functional-coding transcriptomic analyses.
    \item Add gene overrepresentation functionality `test_gene_overrepresentation`.
    \item Add github website.
    \item Seep up data frame vadidation.
    \item Several bug fixes.
}}

\section{Changes in version 1.3.2, Bioconductor 3.13 Release}{
\itemize{
    \item Tidybulk now operates natively with SummarizedExperment data container, in a seamless way thanks to tidySummarisedExperiment 10.18129/B9.bioc.tidySummarizedExperiment
    \item Added robust edgeR as it outperforms many other methods as shown here doi.org/10.1093/nargab/lqab005
    \item Added test stratifiction cellularity, to easily calculate Kaplan-Meier curves
    \item Production of SummarizedExperiment from BAM or SAM files
    \item Added treat method to edgeR and voom differential transcription tests doi.org/10.1093/bioinformatics/btp053
    \item Added the method as_SummarizedExperiment
    \item Vastly improved test_gene_enrichment
    \item Added test_gene_rank, based on GSEA
    \item Several bug fixes.
}}

\section{Changes in version 1.5.5, Bioconductor 3.14 Release}{
\itemize{
    \item Added user-defined gene set for gene rank test
    \item Sped up aggregate_transcripts for large scale tibbles or SummarizedExperiment objects
    \item Allow passing additional arguments to DESeq2 method in test_differential_abundance
    \item Allow scale_abundance to run with a user-defined subset of genes (e.g. housekeeping genes)
    \item Add UMAP to reduce_dimensions()
    \item Several minor fixes, optimisations and documentation improvements
}}

\section{Changes in version 1.7.3, Bioconductor 3.15 Release}{
\itemize{
    \item Improve imputation and other features for sparse counts
    \item Cibersort deconvolution, check 0 counts
    \item Improve missing abundance with force scaling
    \item Other small fixes and messaging
}}

\section{Changes in version 1.7.4, Bioconductor 3.16 Dev}{
\itemize{
    \item Improved deconvolution robustness for SummarizedExperiment, edge cases
    \item Allow mapping of tidybulk_SAM_BAM to non-human genomes
    \item Adopt the vocabulary .feature, .sample, for conversion between SummarizedExperiment and tibble, similarly to tidySummarizedExperiment
    \item Deprecate .contrasts argument if favour of contrasts (with no dot)
    \item Make aggregate_duplicates more robust for tibble and SummarizedExperiment inputs
    \item Deprecate log_tranform argument for all methods for a more generic tranform argument that accepts arbitrary functions
}}

\section{Changes in version 1.9.2, Bioconductor 3.16 Dev}{
\itemize{
    \item Improve aggregate_duplicates for tibble and SummarizedExperiment
    \item Fix epic deconvolution when using DelayedMatrix
    \item Allow as_SummarizedExperiment with multiple columns identifiers for .sample and .feature
}}

\section{Changes in version 2.0.0, Bioconductor 3.19 Release}{
\itemize{
    \item Major refactoring to improve code maintainability and performance. This included the removal of all tbl methods in favor of SummarizedExperiment-based approaches.
    \item Replace deprecated pipe operator \%>\% with native |> operator for improved readability
    \item Refactor functions to use explicit function definitions instead of dplyr pipes
    \item Remove deprecated \code{action} parameter from multiple functions
    \item Remove deprecated \code{as_data_frame} function and clean up related code
    \item Remove all tbl methods in favor of SummarizedExperiment-based approaches
    \item Remove deprecated \code{.sample} and \code{.transcript} parameters from various methods
    \item Deprecate \code{.transcript} parameter in \code{aggregate_duplicates} and introduce \code{feature} parameter
    \item Add \code{feature_column} parameter to \code{deconvolve_cellularity} function
    \item Add \code{keep_integer} functionality to \code{aggregate_duplicates}
    \item Add \code{get_X_cibersort} function and update \code{deconvolve_cellularity} for improved reference handling
    \item Add \code{scale_x_log10_reverse} and \code{scale_y_log10_reverse} functions for enhanced axis transformations
    \item Add \code{formula_design} parameter to \code{identify_abundant} and \code{keep_abundant} methods
    \item Add \code{minimum_count_per_million} parameter to abundance-related methods
    \item Add \code{cores} parameter for dynamic specification of CPU cores during execution
    \item Add comprehensive tests for various functions in the analysis pipeline
    \item Add \code{filterByExpr} function and update methods to support \code{minimum_count_per_million}
    \item Enhance \code{as_SummarizedExperiment} function and deprecate \code{test_stratification_cellularity}
    \item Enhance parameter handling and deprecation warnings in abundance-related methods
    \item Enhance gene enrichment and testing functions for improved robustness and clarity
    \item Enhance \code{aggregate_duplicates} function to robustly handle numeric columns
    \item Update core functions to utilize dynamic core detection
    \item Update functions to use metadata instead of internals for better data handling
    \item Update differential analysis functions and documentation
    \item Update package dependencies and improve documentation
    \item Update examples and documentation to utilize the airway dataset
    \item Update vignettes to replace \code{.contrasts} with \code{contrasts} parameter
    \item Update vignettes to replace tidyverse with specific dplyr, tidyr, tibble, and purrr libraries
    \item Update README and documentation for clarity and completeness
    \item Fix CHECK issues and improve package validation
    \item Fix image paths in vignettes and README for better compatibility
    \item Remove logo image inclusion from vignettes for cleaner presentation
    \item Remove obsolete figures and streamline content
    \item Remove deprecated warnings and redundant messages
    \item Several bug fixes and optimizations
}}

\section{Changes in version 2.1.4, Bioconductor 3.23 Release}{
\itemize{
    \item Fixed bug in the reported variance covered by PCA dimensionality reduction
    \item improved legibility in reduce_dimension (PCA only)
}}