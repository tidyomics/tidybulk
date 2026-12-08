#' Get gene descriptions for human and mouse symbols or Ensembl gene IDs
#'
#' @param .data A tt or tbl object.
#'
#' @return A tbl
#'
#' @examples
#' ## Load airway dataset for examples
#'
#'   data('airway', package = 'airway')
#'   # Ensure a 'condition' column exists for examples expecting it
#'
#'     SummarizedExperiment::colData(airway)$condition <- SummarizedExperiment::colData(airway)$dex
#'
#'
#'
#' describe_transcript(airway)
#'
#' @references
#' Mangiola, S., Molania, R., Dong, R., Doyle, M. A., & Papenfuss, A. T. (2021). tidybulk: an R tidy framework for modular transcriptomic data analysis. Genome Biology, 22(1), 42. doi:10.1186/s13059-020-02233-7
#'
#' Carlson, M. (2019). org.Hs.eg.db: Genome wide annotation for Human. R package version 3.8.2.
#'
#' Carlson, M. (2019). org.Mm.eg.db: Genome wide annotation for Mouse. R package version 3.8.2.
#'
#' @docType methods
#' @rdname describe_transcript-methods
#' @export
#'
#'
setGeneric("describe_transcript", function(.data )
  standardGeneric("describe_transcript"))




#' describe_transcript
#'
#' @importFrom SummarizedExperiment rowData
#' @importFrom tibble enframe
#' @importFrom dplyr distinct
#' @importFrom dplyr group_by
#' @importFrom dplyr summarise
#' @importFrom dplyr ungroup
#' @importFrom dplyr mutate
#' @importFrom dplyr arrange
#' @importFrom dplyr select
#' @importFrom dplyr pull
#' @importFrom dplyr left_join

#'
#' @docType methods
#' @rdname describe_transcript-methods
#'
#' @return A `SummarizedExperiment` object
#'
.describe_transcript_SE = function(.data ) {
  
  # Fix NOTEs
  . = NULL
  
  # Check if package is installed, otherwise install
  check_and_install_packages(c("org.Hs.eg.db", "org.Mm.eg.db", "AnnotationDbi"))
  
  
  # .transcript = enquo(.transcript)
  
  # Transcript rownames by default
  my_transcripts = rownames(.data)
  # .transcript |> 
  # when(
  # 	quo_is_null(.) ~ rownames(.data),
  # 	~ rowData(.data)[,quo_name(.transcript)]
  # )
  
  description_df =
    # Human
    tryCatch(
      .map_transcript_descriptions(org.Hs.eg.db::org.Hs.eg.db, my_transcripts),
      error = function(x) NULL
    ) |>
    c(
      tryCatch(
        .map_transcript_descriptions(org.Mm.eg.db::org.Mm.eg.db, my_transcripts),
        error = function(x) NULL
      )
    ) |>

  # Parse
  unlist() |>
  #unique() |>
  enframe(name = "transcript", value = "description") |>
    
    # Select just one per transcript
    distinct() |>
    group_by(transcript) |>
    slice(1) |>
    ungroup()
  
  # Create description column for all transcripts
  all_transcripts <- rownames(.data)
  description_matched <- description_df[match(all_transcripts, description_df$transcript), "description", drop = TRUE]
  
  # Add description to rowData
  rowData(.data)$description <- description_matched
  
  .data
}

.map_transcript_descriptions <- function(db, transcripts) {
  transcripts <- transcripts[!is.na(transcripts) & nzchar(transcripts)]
  is_ensembl <- grepl("^ENS[A-Z]*G[0-9]+(\\.[0-9]+)?$", transcripts)

  lookup <- function(ids, keys, keytype) {
    if (!length(keys)) {
      return(NULL)
    }

    descriptions <- tryCatch(
      suppressMessages(AnnotationDbi::mapIds(
        db, keys = unique(keys), column = "GENENAME", keytype = keytype,
        multiVals = "first"
      )),
      error = function(x) NULL
    )
    if (is.null(descriptions)) {
      return(NULL)
    }

    setNames(unname(descriptions[keys]), ids)
  }

  ensembl_ids <- transcripts[is_ensembl]
  symbols <- transcripts[!is_ensembl]
  descriptions <- c(
    lookup(symbols, symbols, "SYMBOL"),
    lookup(ensembl_ids, sub("\\.[0-9]+$", "", ensembl_ids), "ENSEMBL")
  )
  descriptions[!is.na(descriptions)]
}

#' describe_transcript
#'
#' @docType methods
#' @rdname describe_transcript-methods
#'
#' @return A consistent object (to the input) including additional columns for transcript symbol
setMethod("describe_transcript", "SummarizedExperiment", .describe_transcript_SE)

#' describe_transcript
#'
#' @docType methods
#' @rdname describe_transcript-methods
#'
#' @return A consistent object (to the input) including additional columns for transcript symbol
setMethod("describe_transcript", "RangedSummarizedExperiment", .describe_transcript_SE)


