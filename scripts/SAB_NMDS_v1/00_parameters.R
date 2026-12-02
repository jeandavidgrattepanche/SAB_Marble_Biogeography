# ===========================
# Input files
# ===========================

OTU_FILE  <- "/Volumes/JayDiii2SSD/01_Bioinfo_2025/Amplicon/00_PSC/forR/data/OTUtable_d1.txt"
META_FILE <- "/Volumes/JayDiii2SSD/01_Bioinfo_2025/Amplicon/00_PSC/forR/data/SAB_2325baccor_metadata_MEv2.txt"
TREE_FILE <-  "/Volumes/JayDiii2SSD/01_Bioinfo_2025/Amplicon/00_PSC/forR/data/OTU_list_ms1.tree"

# ===========================
# Dataset selection
# ===========================
FILTERS <- list(
    city     = c("LMDC2"),#,"LMDC","MEBP"), #"FHNY"), # 
    dataset  = "Environmental",
    molecule = "16Sc"
)
EXCLUDE_SAMPLES <- c(
    "FHNY_29_16Sc",
    "FHNY_23b_16Sc",
    "FHNY_3bs2_16Sc",
    "FHNY_4bs4_16Sc"
#     "LMDC_S4_16Sc",
#     "LMDC_S5_16Sc",
#     "LMDC_S9_16Sc"
)

# ===========================
# Pipeline parameters
# ===========================

MIN_READS        <- 5000
# RARE_DEPTH       <- 5000
RARE_DEPTH       <- "min" #"Q1"
N_RAREFACTIONS   <- 23
RANDOM_SEED      <- 123456
GROUP= "site"
# GROUP= "city"

METHOD <- "NMDS" # "PCoA" # 
DISTANCE <- "bray" #"unifrac" #   
WEIGHTED <- TRUE # FALSE # 
NORMALIZED <- FALSE
K <- 2
TRYMAX <- 200
# AXIS_LIMIT <- 2
AXIS_LIMIT <- NULL