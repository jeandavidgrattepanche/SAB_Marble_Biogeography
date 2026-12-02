
# "We estimated occupancy using repeated rarefaction, quantified its uncertainty, and classified core communities while allowing sensitivity analyses for sequencing depth, sample size, and occupancy threshold."
# 
# SAB_core_pipeline_v3/01_core_functions.R
# │
# ├── 01 Data handling
# |      subset_data()
# |      stratified_sampling()
# |          allocate_sites()
# |          sample_sites()
# │
# ├── 02 Rarefaction
# |     repeat_rarefy()


# 01 Data handling
subset_data <- function(otu, meta, filters = NULL, min_reads = 0, exclude_samples = NULL) {
#   browser()
  ## Filter metadata using dplyr syntax
    meta_sub <- meta
    if (!is.null(filters)) {
        for (v in names(filters)) {
            meta_sub <- meta_sub[meta_sub[[v]] %in% filters[[v]],,drop = FALSE]
        }}  
	if(!is.null(exclude_samples)){
		meta_sub <- meta_sub[
			!meta_sub$Samplename %in% exclude_samples,
			,
			drop = FALSE
		]
	}
  sample_depth <- colSums(otu)[meta_sub$Samplename]
  good_samples <- names(sample_depth)[sample_depth >= min_reads]

  ## Keep only samples present in the OTU table
  samples <- intersect(meta_sub$Samplename, good_samples)
  if(length(samples) == 0)
     stop("No matching samples found.")

  ## Subset OTU table
  otu_sub <- otu[, samples, drop = FALSE]
  
  ## Remove OTUs absent from the selected samples
  keep_otus <- rowSums(otu_sub) > 0
  otu_sub <- otu_sub[keep_otus, , drop = FALSE]
  
  ## Reorder metadata to match OTU table
  meta_sub <- meta_sub[match(samples, meta_sub$Samplename), ]
  rownames(meta_sub) <- meta_sub$Samplename
  missing <- setdiff(meta_sub$Samplename, colnames(otu_sub))

  if(length(missing) > 0){

      warning(length(missing),
              " samples found in metadata but not OTU table.")
  
  }
  cat("---------------------------------\n")
  cat("Subset summary\n")
  cat("---------------------------------\n")
  cat("Samples:", ncol(otu_sub), "\n")
  cat("OTUs before filtering   :", nrow(otu), "\n")
  cat("OTUs after filtering   :", nrow(otu_sub), "\n")
  cat("OTUs removed (absent):", sum(!keep_otus), "\n")
  cat("Minimum reads    :", min_reads, "\n")
  cat("Samples removed by read depth:", sum(sample_depth < min_reads), "\n")
  cat("---------------------------------\n")

  ## Return both objects
  return(list(
    otu = otu_sub,
    meta = meta_sub
 #   parameters = list(filter = deparse(substitute(...)))
 #    history = "subset_data" 
 ))
}

# 02 Rarefaction
repeat_rarefy <- function(otu, depth = RARE_DEPTH, nrep = N_RAREFACTIONS, seed = RANDOM_SEED) {
  cat("rarefying\n")
  set.seed(seed)
	sample_depth <- colSums(otu)
	
	keep <- sample_depth >= depth
	
	if (sum(!keep) > 0)
		cat(sum(!keep), "samples removed before rarefaction\n")
	
	otu <- otu[, keep, drop = FALSE]
  out <- vector("list", nrep)
  for(i in seq_len(nrep)){
    tmp <- t(
      rrarefy(
        t(otu),
        sample = depth
      )
    )
    tmp <- tmp[rowSums(tmp) > 0,, drop = FALSE]
    cat("Rep", i, ":", round((nrow(tmp)/nrow(otu))*100,2), "% of initial OTUs retained after rarefaction\n")
    out[[i]] <- tmp
  }
  names(out) <- paste0("Rep", seq_len(nrep))
  cat("rarefying done\n\n")
  return(out)
}

# 03 NMDS
run_distance <- function(otu, meta, tree = NULL, distance = DISTANCE ){
    ps <- phyloseq(
        otu_table(otu, taxa_are_rows = TRUE),
        sample_data(meta)
    )

    if (!is.null(tree))
        ps <- merge_phyloseq(ps, phy_tree(tree))

    if (distance == "unifrac") {

        dist <- phyloseq::distance(
            ps,
            method = "unifrac",
            weighted = WEIGHTED,
            normalized = NORMALIZED
        )

    } else {

        dist <- phyloseq::distance(
            ps,
            method = distance
        )

    }

    list(
        physeq = ps,
        dist = dist
    )
}

run_ord <- function(dist, method = METHOD ,trymax = TRYMAX, k = K){

    if(method == "NMDS"){

        ord <- vegan::metaMDS(dist, trymax = trymax, k = k )
      # Retry suspicious near-zero stress solutions
        if(ord$stress < 0.001){
            warning("Near-zero NMDS stress detected; retrying with monoMDS")
            ord <- vegan::metaMDS(dist, engine = "monoMDS", trymax = trymax, k = k, previous.best = NULL)
        }
        return(list(ord = ord, stress = ord$stress))
    } else if(method == "PCoA"){
        ord <- ape::pcoa(dist)
        return(list(ord = ord, stress = NA))
    }
}


repeat_ord <- function(rare.list, meta, tree = NULL, distance = DISTANCE, method = METHOD ){
   cat("Running ordination (", length(rare.list), " rarefactions) using ",distance," \n", sep = "")
    out <- vector("list", length(rare.list))

    for(i in seq_along(rare.list)){
        tmp <- run_distance(
            otu = rare.list[[i]],
            meta = meta,
            tree = tree,
            distance = distance
        )
        ord <- run_ord(dist = tmp$dist, method = method)
        out[[i]] <- list(
        	physeq = tmp$physeq,
        	dist = tmp$dist,
        	ord = ord$ord,
        	stress = ord$stress,
        	variance = if(method == "PCoA") 100 * sum(ord$ord$values$Relative_eig[1:2]) else NA_real_)
        if(method == "NMDS"){
            cat(sprintf("Rep %d/%d   Stress = %.4f\n",i,length(rare.list),out[[i]]$stress))
        } else if(method == "PCoA"){
            var <- 100 * sum(out[[i]]$ord$values$Relative_eig[1:2])
            cat(sprintf("Rep %d/%d   Variance = %.2f%%\n",i,length(rare.list),var))
        }
    }
    names(out) <- names(rare.list)
    out

}


# 04a PERMANOVA
run_permanova <- function(dist, meta, group = GROUP){
    form <- as.formula(
    	paste("dist ~", group)
    )
    adonis2(
        form,
        data=meta
    )
}

repeat_permanova <- function(ords.list, meta){
   cat("Running PERMANOVA (", length(ords.list), " rarefactions)\n", sep="")

    out <- vector("list", length(ords.list))
	for(i in seq_along(ords.list)){
		out[[i]] <- run_permanova(ords.list[[i]]$dist, meta)
        cat( sprintf( "Rep %d/%d   R² = %.4f   p = %s\n", i, length(ords.list), out[[i]]$R2[1],format_p(out[[i]]$`Pr(>F)`[1])))
	}
	cat(sprintf("\nMean R² = %.4f ± %4f\n\n",mean(sapply(out, \(x) x$R2[1])),sd(sapply(out, \(x) x$R2[1]))))
    names(out) <- names(ords.list)
    out
}

# 04b dispersion
run_dispersion <- function(dist, meta, group = GROUP){
    bd <- betadisper(
        dist,
        meta[[group]]
    )

    anova(bd)
}

repeat_dispersion <- function(ords.list, meta){
   cat("Running dispersion (", length(ords.list), " rarefactions)\n", sep="")

    out <- vector("list", length(ords.list))
	for(i in seq_along(ords.list)){
		out[[i]] <- run_dispersion(ords.list[[i]]$dist, meta)
        cat( sprintf( "Rep %d/%d   p = %s\n", i, length(ords.list), format_p(out[[i]]$`Pr(>F)`[1])))
	}
	cat(sprintf("\nMean dispersion p = %s ± %s\n\n",format_p(mean(sapply(out, \(x) x$`Pr(>F)`[1]))),format_p(sd(sapply(out, \(x) x$`Pr(>F)`[1])))))
    names(out) <- names(ords.list)
    out
}

#04c plot
plot_ordinas <- function(x, method = METHOD, group = GROUP, legend = TRUE, repn = NULL) {
	if(method == "NMDS"){
        cat("Running NMDS ...")
        scores <- cbind(data.frame(x$ord$points), data.frame(sample_data(x$physeq)))
		colnames(scores)[1:2] <- c("NMDS1", "NMDS2")
		xvar <- "NMDS1"
		yvar <- "NMDS2"
		xlabel <- "NMDS1"
		ylabel <- "NMDS2"
# 		subtitle <- sprintf("Rep = %s \nStress = %.3f",repn,x$stress)
		subtitle <- sprintf("Stress = %.3f",x$stress)
		cat(subtitle, "\n")
	} else if(method == "PCoA"){
        cat("Running PCoA ...")
		scores <- cbind( data.frame(x$ord$vectors), data.frame(sample_data(x$physeq)))
		colnames(scores)[1:2] <- c("PCoA1", "PCoA2")
		var <- x$ord$values$Relative_eig * 100
		xvar <- "PCoA1"
		yvar <- "PCoA2"
		xlabel <- sprintf("PCoA1") # (%.1f%%)", var[1])
		ylabel <- sprintf("PCoA2")# (%.1f%%)", var[2])
# 		subtitle <- sprintf("Rep = %s \n Variance explained: PCoA1 %.1f%% | PCoA2 %.1f%%",repn,var[1],var[2])
		subtitle <- sprintf("PCoA1 %.1f%% | PCoA2 %.1f%%",var[1],var[2])
		cat(subtitle, "\n")
	}
	
	scores <- scores %>%
		group_by(.data[[group]]) %>%
		group_modify(~{
			center <- colMeans(.x[, c(xvar, yvar )])
			S <- cov(.x[, c(xvar, yvar)])
			D2 <- mahalanobis(.x[, c(xvar, yvar)], center = center, cov = S )
			.x$D2 <- D2
			.x$Outside <- D2 > qchisq(0.95, df = 2)
			.x
		}) %>%
		ungroup()
	ellipse_data <- scores |>
		dplyr::group_by(.data[[group]]) |>
		dplyr::filter(n() >= 4) |>
		dplyr::ungroup()
	p <- ggplot( scores, aes( x = .data[[xvar]], y = .data[[yvar]], colour= .data[[group]] ) )+
		geom_point(size=3)+
		stat_ellipse( data = ellipse_data, aes(colour = .data[[group]]) ,type = "norm", level = 0.95)+
		geom_text_repel( data = subset(scores, Outside), aes(label = Samplename), size = 3, show.legend = FALSE, max.overlaps = Inf) +
		labs(x = xlabel,y = ylabel, subtitle = subtitle) 
		
	if(legend){
		p
	} else {
		p + theme(legend.position = "none")
	}
}

plot_ordination_list <- function(
    ords.list,
    method = METHOD,
    group = GROUP,
    ncol = 5
	){
		## First determine common axis limits
# 		cat("Plotting \n")
		if(method == "NMDS"){
			xcol <- "NMDS1"
			ycol <- "NMDS2"
		}else{
			xcol <- "PCoA1"
			ycol <- "PCoA2"
		}
    all_scores <- lapply(ords.list, function(x){
        if(method == "NMDS"){
#             cat("trying NMDS\n")
            tmp <- data.frame(x$ord$points)
        } else {
# 			cat("trying", method,"\n")
            tmp <- data.frame(x$ord$vectors)
        }
        colnames(tmp)[1:2] <- c(xcol,ycol)
        tmp
    })

    xmin <- min(sapply(all_scores, \(d) min(d[[xcol]])))
    xmax <- max(sapply(all_scores, \(d) max(d[[xcol]])))
    ymin <- min(sapply(all_scores, \(d) min(d[[ycol]])))
    ymax <- max(sapply(all_scores, \(d) max(d[[ycol]])))
# 	cat("plotting area done")
    plots <- lapply(
        seq_along(ords.list),
        function(i){
            plot_ordinas(
                ords.list[[i]],
                method = method,
                group = group,
                legend = FALSE,
                names(ords.list)[[i]]
             ) +
#                 coord_cartesian(
# #                     xlim = c(xmin, xmax),
# #                     ylim = c(ymin, ymax)
#                     xlim = c(-AXIS_LIMIT, AXIS_LIMIT),
#                     ylim = c(-AXIS_LIMIT, AXIS_LIMIT)
#                 ) +
               labs (title = names(ords.list)[i])
        }
    )
    plots <- if (is.null(AXIS_LIMIT)) {
        plots
    } else {
        plots + coord_cartesian(
            xlim = c(-AXIS_LIMIT, AXIS_LIMIT),
            ylim = c(-AXIS_LIMIT, AXIS_LIMIT))
    }
	nplots <- length(plots)
	ncol <- ceiling(sqrt(nplots))
	nrow <- ceiling(nplots / ncol)
    legend <- cowplot::get_legend(plot_ordinas(ords.list[[1]],legend = TRUE) +
		theme(legend.position = "bottom", legend.title = element_blank(),legend.text = element_text(size = 8)))
    panel <- cowplot::plot_grid(plotlist = plots, ncol = ncol)
    panel <- ggplot2::ggplotGrob(panel)
    class(panel)
    class(legend)
#     cat("Assembling multipanel figure...\n")
# # 	cat("Panel class:", class(panel), "\n")
# # 	cat("Legend class:", class(legend), "\n")
# # 	print(legend)
# 	grid::grid.newpage()
# 	cowplot::plot_grid(panel, legend, ncol = 1, rel_heights = c(1, 0.08))
# # 	if (is.null(legend)) {
# # 		warning("No legend found.")
# # 		return(panel)
# # 	} else {
# # 		return(cowplot::plot_grid(panel,legend,ncol = 1,rel_heights = c(1, 0.08)))
# # 	}
	cat("Assembling multipanel figure...\n")
	
	test1 <- cowplot::plot_grid(
		panel,
		ncol = 1
	)
	
	cat("Panel OK\n")
	
	test2 <- cowplot::plot_grid(
		legend,
		ncol = 1
	)
	
	cat("Legend OK\n")
	
	test3 <- cowplot::plot_grid(
		panel,
		legend,
		ncol = 1,
		rel_heights = c(1,0.08)
	)
	
	cat("Done\n")
	
	test3

}

# 05 Utilities
pipeline_summary <- function(){

    cat("\n")
    cat("========================================\n")
    cat("NMDS Pipeline Parameters\n")
    cat("========================================\n")
    cat("Grouping variable           :", GROUP, "\n")
    cat("Minimum reads               :", MIN_READS, "\n")
    cat("Rarefaction depth           :", RARE_DEPTH, "\n")
    cat("Rarefactions                :", N_RAREFACTIONS, "\n")
    cat("Random seed                 :", RANDOM_SEED, "\n")
    cat("Distance metric             :", DISTANCE, "\n")
    cat("weighted metric             :", WEIGHTED, "\n")
    cat("NMDS dimensions             :", K, "\n")
    cat("Trymax                      :", TRYMAX, "\n")
    cat("========================================\n\n")

}

check_alignment <- function(otu, meta){

    stopifnot(
        identical(
            colnames(otu),
            meta$Samplename
        )
    )
}

stress_summary <- function(nmds.list){
    sapply(nmds.list, \(x) x$stress) }

summarize_ordination <- function(
    ords.list,
    rare.list,
    otu.original,
    permanova,
    dispersion,
    method = METHOD
){

    out <- vector("list", length(rare.list))

    for(i in seq_along(rare.list)){

        otu <- rare.list[[i]]

        ## Ordination quality
        quality <- if(method == "NMDS"){
            ords.list[[i]]$stress
        } else {
            ords.list[[i]]$variance
        }

        out[[i]] <- data.frame(
            Replicate = names(rare.list)[i],
            Samples = ncol(otu),
            Rarefaction = unique(colSums(otu))[1],
            OTU_retained = 100 * sum(rowSums(otu) > 0) / nrow(otu.original),
            Reads_retained = 100 * sum(otu) / sum(otu.original),
            Quality = quality,
            PERMANOVA_R2 = permanova[[i]]$R2[1],
            PERMANOVA_p = permanova[[i]]$`Pr(>F)`[1],
            Dispersion_p = dispersion[[i]]$`Pr(>F)`[1]
        )
    }

    do.call(rbind, out)
}


format_p <- function(p){
    if(is.na(p))
        return("NA")

    if(p < 0.001){
        sprintf("%.2e", p)
    } else {
        sprintf("%.3f", p)
    }

}