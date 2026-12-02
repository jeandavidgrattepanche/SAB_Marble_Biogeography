#==========
# LIBRARY
#=========
library(vegan)
library(dplyr)
library(phyloseq)
library(ggplot2)
library(ggrepel)
library(ape)

source("00_parameters.R")
source("01_functions.R")

pipeline_summary()

# 01 Import
otu <- read.delim(OTU_FILE, row.names = 1, check.names = FALSE)
meta <- read.delim(META_FILE)
TREE <- read_tree(TREE_FILE)

dat <- subset_data(
    otu,
    meta,
    filters = FILTERS,
    min_reads = MIN_READS,
    exclude_samples = EXCLUDE_SAMPLES
)

check <- check_alignment(
    dat$otu,
    dat$meta
)
# print(check)

sample_depth <- colSums(dat$otu)

if (is.character(RARE_DEPTH)) {
    if (RARE_DEPTH == "min") {
        RARE_DEPTH <- min(sample_depth)
    } else if (RARE_DEPTH == "Q1") {
        RARE_DEPTH <- unname(quantile(sample_depth, 0.25))
    } else {
        stop("Unknown RARE_DEPTH option.")
    }
}

cat("Rarefaction depth:", RARE_DEPTH, "\n")


rare.list <- repeat_rarefy(
    dat$otu
)

ords.list <- repeat_ord(
    rare.list,
    dat$meta,
    tree = TREE
)

#==============================
# Environmental fitting (envfit)
#==============================
if (METHOD == "NMDS") {

  # Environmental metadata
  env_meta <- dat$meta

  # Convert sampling time to decimal hours
  env_meta$Time <- as.POSIXct(
    env_meta$time,
    format = "%H:%M",
    tz = "UTC"
  )

  env_meta$Hour <- as.numeric(format(env_meta$Time, "%H")) +
                   as.numeric(format(env_meta$Time, "%M")) / 60

  # Select environmental variables
  env <- env_meta %>%
    dplyr::select(Hour, AirT, stoneT, RH)

  # Use the first rarefaction
  nmds <- ords.list[[1]]$ord

  # Extract NMDS coordinates
  scores <- as.data.frame(vegan::scores(nmds, display = "sites"))

  # Align environmental data with NMDS samples
  env <- env[match(rownames(scores), rownames(env_meta)), , drop = FALSE]

  # Keep samples with complete environmental data
  keep <- complete.cases(env)

  cat("Samples used for envfit:", sum(keep), "\n")

  # Fit environmental vectors
  fit <- vegan::envfit(
    scores[keep, , drop = FALSE],
    env[keep, , drop = FALSE],
    permutations = 999
  )

  print(fit)

  # Plot NMDS with environmental vectors
  plot(nmds)
  plot(fit, add = TRUE, col = "red", p.max = 0.05)
}


stress_res <- stress_summary(ords.list)
# print(stress_res)

# permanova <- run_permanova(
#    ords.list$Rep1$dist,
#     dat$meta
# )
# 
# dispersion <- run_dispersion(
#     ords.list$Rep1$dist,
#     dat$meta
# )


permanova.list <- repeat_permanova(
    ords.list,
    dat$meta
)

# Partial dbRDA
print("conditional dbRDA")
mod <- vegan::dbrda(
  ords.list[[1]]$dist ~ site + Condition(Hour + AirT + stoneT + RH),
  data = env_meta
)

anova(mod, permutations = 999)
RsquareAdj(mod)

print("unconditional dbRDA")
modu <- vegan::dbrda(
  ords.list[[1]]$dist ~ Hour + AirT + stoneT + RH,
  data = env_meta
)

anova(modu, permutations = 999)
RsquareAdj(modu)
dispersion.list <- repeat_dispersion(
    ords.list,
    dat$meta
)

# plot <- plot_ordinas(ords.list$Rep1)
plot <- plot_ordination_list(ords.list)
plot(plot)

# summary.table <- data.frame(
#     Replicate = names(rare.list),
#     Samples = sapply(rare.list, ncol),
#     Reads = sapply(rare.list, function(x) unique(colSums(x))),
#     OTU_retained = sapply(
#         rare.list,
#         function(x)
#             100 * sum(rowSums(x) > 0) / nrow(dat$otu)
#     ),
#     Reads_retained = sapply(
#         rare.list,
#         function(x)
#             100 * sum(x) / sum(dat$otu)
#     ),
#     Quality = if(METHOD == "NMDS")
#         sapply(ords.list, function(x) x$stress)
#     else
#         sapply(ords.list, function(x)
#             100 * sum(x$ord$values$Relative_eig[1:2])),
#     PERMANOVA_R2 = sapply(permanova.list, function(x) x$R2[1]),
#     PERMANOVA_p = sapply(permanova.list, function(x) x$`Pr(>F)`[1]),
#     Dispersion_p = sapply(dispersion.list, function(x) x$`Pr(>F)`[1])
# )

summary.table <- summarize_ordination(
    ords.list,
    rare.list,
    otu.original = dat$otu,
    permanova = permanova.list,
    dispersion = dispersion.list
)

print(summary.table)
summary(summary.table)
print(table(dat$meta$city))
