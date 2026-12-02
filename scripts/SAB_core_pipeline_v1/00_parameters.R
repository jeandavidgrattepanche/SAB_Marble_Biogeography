# ===========================
# Input files
# ===========================

OTU_FILE  <- "/Volumes/JayDiii2SSD/01_Bioinfo_2025/Amplicon/00_PSC/forR/data/OTUtable_d1.txt"
META_FILE <- "/Volumes/JayDiii2SSD/01_Bioinfo_2025/Amplicon/00_PSC/forR/data/SAB_2325baccor_metadata_ME.txt"

# ===========================
# Dataset selection
# ===========================
FILTERS <- list(
    city     = c("FHNY","LMDC"), #c("LMDC1", "LMDC2"), #
    dataset  = "Environmental",
    molecule = "16Sc"
)

GROUP      <- "city"

# ===========================
# Pipeline parameters
# ===========================

MIN_READS        <- 5000
RARE_DEPTH       <- 6419
N_RAREFACTIONS   <- 20
MAX_ABSENCES <- NULL #3 before
CORE_THRESHOLD <- 0.90
RANDOM_SEED      <- 1234
MIN_COUNT        <- 1
MIN_REL_ABUND    <- 0.0005

# Balanced core sensitivity analysis
N_ITER <- 1000
N_PER_SITE <- 6
OUTDIR <- sprintf(
    "balanced_core_n%d_threshold%g_iter%d",
    N_PER_SITE,
    CORE_THRESHOLD * 100,
    N_ITER
)