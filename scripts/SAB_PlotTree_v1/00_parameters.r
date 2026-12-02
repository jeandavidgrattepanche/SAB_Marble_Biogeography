# ======================================================
# USER PARAMETERS
# ======================================================

TREE_FILE <- "/Volumes/JayDiii2SSD/01_Bioinfo_2025/Amplicon/00_PSC/forR/SAB_PlotTree_v1/data/SAB_core_tree.nwk"
CORE_FILE <- "/Volumes/JayDiii2SSD/01_Bioinfo_2025/Amplicon/00_PSC/forR/SAB_core_pipeline_v1/CoreOTUs.tsv"
OUTPUT_FILE <- "/Volumes/JayDiii2SSD/01_Bioinfo_2025/Amplicon/00_PSC/forR/SAB_PlotTree_v1/CoreTree.pdf"


# Which group(s) should be treated as the ingroup?
INGROUP <- c("B")          # bacteria
# INGROUP <- c("E")        # eukaryotes
# INGROUP <- c("A")        # archaea
# INGROUP <- c("B","A")    # bacteria + archaea

# Taxonomic level used for coloring
LABEL_LEVELS <- c("Order", "Class", "Phylum")
TAX_LEVEL <- "LabelTaxon"      # Kingdom, Phylum, Class, Order, Family or LabelTaxon for both accurate and biologically sensible
MIN_OTU_PER_CLADE <- 1
## Minimum number of OTUs required to label a clade
LABEL_MIN_OTU <- 1
POINT_SIZE <- c(2,6)
## NULL = label all taxa passing LABEL_MIN_OTU
## otherwise only label the taxa listed here
LABEL_TAXA <- NULL
# LABEL_TAXA <- c(
#     "Proteobacteria",
#     "Actinobacteriota",
#     "Bacteroidota",
#     "Cyanobacteria",
#     "Firmicutes"
# )

# OTU label colors
CLASS_COLORS <- c(
    "Shared Core" = "#D73027",
    "FHNY Specific"   = "#1A9850",
    "LMDC Specific"   = "#E69F00",
    "Shared" = "#756BB1"
)

OUTGROUP_COLOR <- "grey75"
OTU_BRANCH_COLOR <- "black"
CORE_GROUP_COLUMN <- "CoreType"
GROUPS <- c("FHNY", "LMDC") #, "MEBP")
