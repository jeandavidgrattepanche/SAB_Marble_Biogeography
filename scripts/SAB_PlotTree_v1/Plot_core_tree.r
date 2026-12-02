# NOTE (2026-09-23)
# ggtree 3.16.3 with ggplot2 4.0.3 produces the warning:
# "In fortify(data, ...) : Arguments in `...` must be used."
# The warning occurs with:
#
#   library(ape)
#   library(ggtree)
#   tr <- rtree(20)
#   ggtree(tr)
#
# Therefore it is unrelated to this script.

library(ape)
library(ggtree)
library(ggplot2)
library(dplyr)
library(stringr)

source("00_parameters.r")

## import data
tree <- read.tree(TREE_FILE)
# tree$edge.length <- log1p(tree$edge.length)

core <- read.delim(CORE_FILE,
                   sep="\t",
                   stringsAsFactors=FALSE)

group_cols <- GROUPS

core$Occupancy <- apply(core[, group_cols], 1, max)

for(g in group_cols){
    idx <- core[[CORE_GROUP_COLUMN]] == paste(g, "Specific")
    core$Occupancy[idx] <- core[idx, g]
}


best_taxon <- function(df, levels){
    out <- rep(NA_character_, nrow(df))
    for(level in levels){
        if(!level %in% names(df)){
            warning("Taxonomic column missing: ", level)
            next
        }
        idx <- is.na(out) | out == ""
        out[idx] <- df[[level]][idx]
    }
    out
}

## Parse tip for taxonomy and OTU
tips <- tibble(label = tree$tip.label)
tips <- tips %>%
    mutate(
        TipType = case_when(
            str_detect(label,"^OTU") ~ "OTU",
            str_detect(label,"\\|B_") ~ "B",
            str_detect(label,"\\|A_") ~ "A",
            str_detect(label,"_E_") ~ "E",
            TRUE ~ "Unknown"
        )
    )

## Extract taxonomy
extract_tax <- function(x){
	## Bacteria / Archaea
    if(str_detect(x,"\\|[BA]_")){
#        
		x <- str_split(x,"\\|")[[1]][2]
		x <- sub("^[A-Z]_","",x)
		fields <- str_split(x,"_")[[1]]
		return(c(
			Phylum = fields[1],
			Class  = fields[2],
			Order  = str_remove(fields[3],"'$"),
			Family = ifelse(length(fields)>=4,fields[4],NA)
		))
	}
	## Eukaryota
    if(str_detect(x, "_E_")){

        fields <- str_split(x, "_")[[1]]

        ## remove accession
        fields <- fields[-c(1,2)]
		return(c(
			Phylum = fields[1],
			Class  = fields[2],
			Order  = fields[3],
			Family = ifelse(length(fields)>=4,fields[4],NA)
		))
	}
	c(NA,NA,NA,NA)
}
tax <- t(sapply(tips$label,extract_tax))
tips <- bind_cols(tips,as.data.frame(tax))

## OTU lavel colors
tips <- tips %>%
    left_join(core %>%
                select(OTU,
                       all_of(CORE_GROUP_COLUMN),
                       Occupancy),
              by=c("label"="OTU")
    ) 
cat("LABEL_LEVELS:", LABEL_LEVELS, "\n")
cat("Missing columns:", setdiff(LABEL_LEVELS, names(tips)), "\n")

tips$LabelTaxon <- best_taxon(tips, LABEL_LEVELS)

## plot the tree
p <- ggtree(tree) #, branch.length = "none") 


p$data <- p$data %>%
    left_join(
        tips %>%
            select(label, TipType, !!sym(CORE_GROUP_COLUMN), Occupancy, !!sym(TAX_LEVEL)),
        by = "label"
    )

cat(sum(!is.na(p$data[[CORE_GROUP_COLUMN]])), "OTUs matched\n")
cat(length(unique(na.omit(p$data[[TAX_LEVEL]]))), TAX_LEVEL, "identified\n")

tips <- p$data %>%
	filter(isTip)
tips %>%
    count(.data[[TAX_LEVEL]], sort = TRUE)
table(tips[[TAX_LEVEL]])

refs <- tips %>%
	filter(TipType %in% INGROUP)
	
taxa <- sort(unique(na.omit(refs[[TAX_LEVEL]])))


for(taxon in taxa) {
	ref <- refs %>%
		filter(.data[[TAX_LEVEL]] == taxon) %>%
		pull(label)
	## skip small clades
	if(length(ref) < LABEL_MIN_OTU)
		next
	## Optional user-defined filter
	if(!is.null(LABEL_TAXA)){
		if(!(taxon %in% LABEL_TAXA))
			next
	}
	## this is to keep reference using MRCA even for only 1 reference
	if(length(ref) == 1){
		tip <- match(ref, tree$tip.label)
		if(!is.na(tip))
			## parent node of the tip
			node <- tree$edge[tree$edge[,2] == tip, 1]
		else
			node <- NULL	
	} else {
		node <- ape::getMRCA(tree, ref)
	}
	if(is.null(node))
		next	
	p <- p +
		geom_cladelab(
			node = node,
			label = taxon,
			align = TRUE,
			fontsize = 4)
	}
	
rainbow <- p +
		geom_tippoint(
			data = p$data[!is.na(p$data[[CORE_GROUP_COLUMN]]),],
			aes(
				fill = .data[[CORE_GROUP_COLUMN]],
				size = Occupancy
			),
			shape = 21,
			colour = "black",
			stroke = 0.2
		)+
    scale_fill_manual(values = CLASS_COLORS, name=NULL) +
    scale_size_continuous(name = "Occupancy", range = POINT_SIZE) +
    theme_tree2()+
    scale_x_continuous(expand = expansion(mult = c(0.0, 0.5)))
    
ggsave(
    filename = OUTPUT_FILE,
    plot = rainbow,
    width = 10,
    height = 12,
    units = "in",
    dpi = 600,
    bg = "white"
)

# print(rainbow)

