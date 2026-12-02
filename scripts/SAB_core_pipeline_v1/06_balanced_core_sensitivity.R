
# ============================================================
# Balanced core sensitivity analysis
# N_PER_SITE samples per site, x sites per city, N_ITER iterations
# Run after 04_run_pipeline.R
# ============================================================
source("00_parameters.R")
# N_ITER <- 10
# N_PER_SITE <- 6
# OUTDIR <- "balanced_core_validation90_th"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# Original core classification
reference <- classified[, c("OTU", "CoreType")]
# core_types <- c("Sharedl Core", "FHNY Specific", "LMDC Specific")
# core_types <- c("Shared Core", "LMDC1 Specific", "LMDC2 Specific")
core_types <- c(
    "Shared Core",
    paste0(FILTERS$city, " Specific")
)
# Check eligible samples
site_counts <- table(dat$meta$city, dat$meta$site)
print(site_counts)

# eligible <- dat$meta[dat$meta$city %in% c("FHNY", "LMDC"), ]
# eligible <- dat$meta[dat$meta$city %in% c("LMDC1", "LMDC2"), ]
eligible <- dat$meta[
    dat$meta$city %in% FILTERS$city,]
site_groups <- split(eligible$Samplename,
                     interaction(eligible$city, eligible$site,
                                 drop = TRUE))

stopifnot(length(site_groups) == 8L)
stopifnot(all(lengths(site_groups) >= N_PER_SITE))

# Select exactly 7 samples per site
balanced_subset <- function(dat, seed) {
    set.seed(seed)

    selected <- unlist(
        lapply(site_groups, function(ids)
            sample(ids, N_PER_SITE)),
        use.names = FALSE
    )

    selected <- colnames(dat$otu)[
        colnames(dat$otu) %in% selected
    ]

    list(
        otu = dat$otu[, selected, drop = FALSE],
        meta = dat$meta[
            match(selected, dat$meta$Samplename),
            , drop = FALSE
        ]
    )
}

# Set comparison metrics
compare_sets <- function(ref, test) {
    intersection <- length(intersect(ref, test))
    union <- length(union(ref, test))

    c(
        Reference = length(ref),
        Balanced = length(test),
        Recovery = if (length(ref))
            intersection / length(ref) else NA_real_,
        Jaccard = if (union)
            intersection / union else 1
    )
}

results <- list()
otu_results <- list()

for (i in seq_len(N_ITER)) {

    cat("Balanced iteration", i, "/", N_ITER, "\n")

    balanced <- balanced_subset(dat, RANDOM_SEED + i)

    # Same rarefaction and occupancy functions
    rare_bal <- repeat_rarefy(
        balanced$otu,
        depth = RARE_DEPTH,
        nrep = N_RAREFACTIONS,
        seed = RANDOM_SEED + i
    )

    occ_bal <- estimate_occupancy(
        rare_bal,
        meta = balanced$meta,
        group = GROUP,
        min_count = MIN_COUNT,
        min_rel = MIN_REL_ABUND
    )

    classified_bal <- classify_core(
        occ_bal,
        max_abs = MAX_ABSENCES,
        threshold = CORE_THRESHOLD
    )$core

    # Compare core membership within each category
    for (type in core_types) {

        ref_ids <- reference$OTU[
            reference$CoreType == type
        ]
        bal_ids <- classified_bal$OTU[
            classified_bal$CoreType == type
        ]

        metrics <- compare_sets(ref_ids, bal_ids)

        results[[length(results) + 1]] <- data.frame(
            Iteration = i,
            CoreType = type,
            t(metrics),
            row.names = NULL
        )
    }

    # Retain classifications for each OTU
    otu_results[[i]] <- data.frame(
        Iteration = i,
        OTU = reference$OTU[
            reference$CoreType %in% core_types]
    ) |>
       dplyr::left_join(
            classified_bal[, c("OTU", "CoreType")],
            by = "OTU"
    )
}

results <- do.call(rbind, results)
otu_results <- do.call(rbind, otu_results)

# Summarize metrics
summary_results <- results |>
    dplyr::group_by(CoreType) |>
    dplyr::summarise(
        Reference = first(Reference),
        MedianBalanced = median(Balanced),
        LowerBalanced = quantile(Balanced, 0.025),
        UpperBalanced = quantile(Balanced, 0.975),
        MedianRecovery = median(Recovery, na.rm = TRUE),
        MedianJaccard = median(Jaccard),
        .groups = "drop"
    )

# Classification stability for original core OTUs
stability <- otu_results |>
    dplyr::left_join(
        reference,
        by = "OTU",
        suffix = c("_balanced", "_reference")
    ) |>
    dplyr::filter(CoreType_reference %in% core_types) |>
    dplyr::group_by(OTU, CoreType_reference) |>
    dplyr::summarise(
        ClassificationConsistency =
            mean(!is.na(CoreType_balanced) & 
            CoreType_balanced == CoreType_reference),
        .groups = "drop"
    )
print(table(
    otu_results$OTU[
        otu_results$OTU %in% reference$OTU
    ]
))
write.csv(results,
          file.path(OUTDIR, "balanced_iterations.csv"),
          row.names = FALSE)

write.csv(summary_results,
          file.path(OUTDIR, "balanced_summary.csv"),
          row.names = FALSE)

write.csv(stability,
          file.path(OUTDIR, "balanced_OTU_stability.csv"),
          row.names = FALSE)

print(summary_results)
