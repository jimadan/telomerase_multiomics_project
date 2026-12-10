`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

find_project_root <- function() {
  runner_file <- sys.frames()[[1]]$ofile %||% ""

  candidates <- unique(c(
    if (nzchar(runner_file)) {
      dirname(dirname(normalizePath(
        runner_file,
        mustWork = FALSE
      )))
    },
    getwd(),
    file.path(
      getwd(),
      "telomerase_multiomics_project"
    )
  ))

  for (candidate in candidates) {
    if (
      file.exists(file.path(candidate, "R", "00_setup.R")) &&
        file.exists(file.path(candidate, "config", "transcriptomics.tsv")) &&
        file.exists(file.path(candidate, "config", "epigenomics.tsv"))
    ) {
      return(
        normalizePath(
          candidate,
          winslash = "/",
          mustWork = TRUE
        )
      )
    }
  }

  stop(
    "Could not find project root",
    call. = FALSE
  )
}


setwd(find_project_root())


pipeline_steps <- c(
  "R/00_setup.R",
  # ==========================
  # Transcriptomics
  # ==========================

  "R/transcriptomics/01_qc_normalization.R",
  "R/transcriptomics/02_differential_expression.R",
  "R/transcriptomics/03_enrichment.R",
  "R/transcriptomics/04_meta_analysis.R",
  "R/transcriptomics/05_telomere_signature.R",
  "R/transcriptomics/06_external_signatures.R",
  "R/transcriptomics/07_telomere_aging_index.R",
  "R/transcriptomics/08_visualization.R",


  # ==========================
  # Epigenomics
  # ==========================

  "R/epigenomics/01_epigenomic_qc.R",
  "R/epigenomics/02_differential_methylation.R",
  "R/epigenomics/03_regulatory_enrichment.R",
  "R/epigenomics/04_epigenetic_age.R",
  "R/epigenomics/05_epigenomic_visualization.R",


  # ==========================
  # Exploratory cross-study comparison of unpaired transcriptomic and methylation cohorts
  # ==========================

  "R/integration/01_exploratory_cross_study_overlap.R",
  "R/integration/02_exploratory_cross_study_overlap_visualization.R"
)


for (step in pipeline_steps) {
  if (!file.exists(step)) {
    warning(
      "Skipping missing step: ",
      step
    )
    next
  }


  message(
    "\n>>> Running ",
    step
  )

  source(step)
}


message(
  "\nCross-study analysis pipeline finished."
)
