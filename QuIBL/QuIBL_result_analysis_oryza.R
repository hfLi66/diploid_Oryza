#!/usr/bin/env Rscript

################################################################################
# QuIBL result analysis script for diploid Oryza 3973 single-copy gene trees
#
# Author: ChatGPT, customized for your current three files
# Date: 2026-06-17
# Version: v2 fixed for species trees with missing/zero branch lengths
#
# Input files expected in the current working directory:
#   1) alltree.nwk
#      - Species tree / reference tree used to judge whether a QuIBL topology is
#        concordant or discordant with the species tree.
#   2) 220-dsf3973_results_qulbl(1).csv
#      - QuIBL output table. It should contain columns:
#        triplet, outgroup, C1, C2, mixprop1, mixprop2,
#        lambda2Dist, lambda1Dist, BIC2Dist, BIC1Dist, count
#   3) 3973_singcopy_gene(2).tree
#      - Original gene trees. This script uses it for a basic consistency check.
#        More detailed per-locus model-fitting plots are optional and require quiblR.
#
# Main outputs will be written to:
#   QuIBL_analysis_results/
#
# Why this script does not rely on quiblR as a required package:
#   quiblR is useful, but it is an old GitHub R package and can be inconvenient to
#   install on a cluster because of dependency/version issues. Therefore, this
#   script implements the essential post-processing steps directly with ape + base R.
#   If quiblR is installed, an optional diagnostic section can be enabled below.
################################################################################

############################
# 0. User-editable settings #
############################

# Input file paths. If you put this script in the same directory as your three files,
# you normally do not need to change these.
SPECIES_TREE_FILE <- "alltree.nwk"
QUIBL_CSV_FILE    <- "220-dsf3973_results_qulbl.csv"
GENE_TREE_FILE    <- "3973_singcopy_gene.tree"

# The total outgroup used to root the full gene trees / species tree.
# In your alltree.nwk, the outgroup is "leer".
TOTAL_OUTGROUP <- "leer"

# BIC threshold used by QuIBL tutorial:
# two-distribution model is accepted only if BIC2Dist is at least 10 lower than BIC1Dist.
# Equivalently: deltaBIC = BIC2Dist - BIC1Dist < -10.
BIC_THRESHOLD <- 10

# Output directory.
OUT_DIR <- "QuIBL_analysis_results"

# Set TRUE if you have quiblR installed and want to generate optional per-locus
# diagnostic plots for the strongest candidate triplet/topology.
# The main analysis does NOT need quiblR.
RUN_OPTIONAL_QUIBLR_DIAGNOSTIC <- FALSE

########################################
# 1. Package checking and file checking #
########################################

check_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      paste0(
        "Package '", pkg, "' is required but not installed.\n",
        "Install it in R with:\n",
        "install.packages('", pkg, "')\n"
      ),
      call. = FALSE
    )
  }
}

check_pkg("ape")
# ggplot2 is optional. If unavailable, the script still writes all CSV summaries.
HAS_GGPLOT2 <- requireNamespace("ggplot2", quietly = TRUE)

for (f in c(SPECIES_TREE_FILE, QUIBL_CSV_FILE, GENE_TREE_FILE)) {
  if (!file.exists(f)) {
    stop(paste0("Input file not found: ", f, "\nCurrent working directory is: ", getwd()), call. = FALSE)
  }
}

if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

message("[1/8] Packages and input files checked.")

###############################
# 2. Read species tree + data #
###############################

species_tree <- ape::read.tree(SPECIES_TREE_FILE)
if (inherits(species_tree, "multiPhylo")) {
  message("Species tree file contains multiple trees; using the first tree only.")
  species_tree <- species_tree[[1]]
}

# Root species tree by the total outgroup when possible.
# This is important because the species-tree-concordant topology is defined on a rooted tree.
if (TOTAL_OUTGROUP %in% species_tree$tip.label) {
  species_tree <- ape::root(species_tree, outgroup = TOTAL_OUTGROUP, resolve.root = TRUE)
}

# Some species-tree Newick files contain missing branch lengths for terminal edges
# or zero-length branches near the root. That is fine for topology-based QuIBL
# post-processing, but ape::node.depth.edgelength() will fail when edge.length
# contains NA/NaN/Inf. Therefore, this script does NOT use branch-length depth
# to decide the species-tree triplet topology. We still replace non-finite edge
# lengths by 0 to make downstream plotting/printing safer.
if (!is.null(species_tree$edge.length)) {
  bad_edge <- !is.finite(species_tree$edge.length)
  if (any(bad_edge)) {
    message("Species tree has ", sum(bad_edge), " missing/non-finite branch lengths; replacing them by 0 for topology-based analysis.")
    species_tree$edge.length[bad_edge] <- 0
  }
}
species_tree <- ape::reorder.phylo(species_tree, order = "postorder")

quibl <- read.csv(QUIBL_CSV_FILE, stringsAsFactors = FALSE, check.names = FALSE)
quibl$row_id_original <- seq_len(nrow(quibl))

required_cols <- c(
  "triplet", "outgroup", "C1", "C2", "mixprop1", "mixprop2",
  "lambda2Dist", "lambda1Dist", "BIC2Dist", "BIC1Dist", "count"
)
missing_cols <- setdiff(required_cols, colnames(quibl))
if (length(missing_cols) > 0) {
  stop(paste0("The QuIBL CSV is missing required columns: ", paste(missing_cols, collapse = ", ")), call. = FALSE)
}

# Clean character columns and force numeric columns.
quibl$triplet  <- trimws(as.character(quibl$triplet))
quibl$outgroup <- trimws(as.character(quibl$outgroup))
num_cols <- c("C1", "C2", "mixprop1", "mixprop2", "lambda2Dist", "lambda1Dist", "BIC2Dist", "BIC1Dist", "count")
for (x in num_cols) quibl[[x]] <- as.numeric(quibl[[x]])

message("[2/8] Species tree and QuIBL CSV loaded.")

############################################
# 3. Helper functions for rooted triplets   #
############################################

split_triplet <- function(triplet_string) {
  taxa <- unlist(strsplit(triplet_string, "_", fixed = TRUE))
  taxa <- trimws(taxa)
  taxa <- taxa[taxa != ""]
  if (length(taxa) != 3) {
    stop(paste0("Triplet name does not contain exactly three taxa: ", triplet_string), call. = FALSE)
  }
  return(taxa)
}

get_descendant_tips <- function(tree, node) {
  n_tip <- length(tree$tip.label)
  if (is.na(node)) return(NA_character_)
  if (node <= n_tip) return(tree$tip.label[node])
  return(ape::extract.clade(tree, node)$tip.label)
}

get_species_tree_triplet_info <- function(triplet_string, tree) {
  taxa <- split_triplet(triplet_string)

  missing_taxa <- setdiff(taxa, tree$tip.label)
  if (length(missing_taxa) > 0) {
    stop(
      paste0(
        "Taxa in triplet not found in species tree: ",
        paste(missing_taxa, collapse = ", "),
        " | triplet = ", triplet_string
      ),
      call. = FALSE
    )
  }

  # Robust topology-only method:
  # For a rooted three-taxon tree, the species-tree sister pair is the only pair
  # whose MRCA is nested below the MRCA of all three taxa. This avoids using
  # branch lengths, so it works even when the Newick file has missing terminal
  # lengths or zero-length branches.
  pair_list <- combn(taxa, 2, simplify = FALSE)
  mrca_all <- ape::getMRCA(tree, taxa)
  mrca_nodes <- sapply(pair_list, function(p) ape::getMRCA(tree, p))

  nested_pairs <- which(!is.na(mrca_nodes) & mrca_nodes != mrca_all)

  if (length(nested_pairs) == 1) {
    best_i <- nested_pairs[1]
    ambiguous <- FALSE
  } else {
    # If no unique nested MRCA exists, the triplet is unresolved under the given
    # rooted species tree. We still assign the first pair as a fallback so that
    # the script can finish, but the row is flagged as ambiguous.
    best_i <- 1
    ambiguous <- TRUE
    warning(
      paste0(
        "Triplet topology is ambiguous/unresolved in species tree: ",
        triplet_string,
        ". Please check whether the species tree has a polytomy or rooting issue."
      ),
      call. = FALSE
    )
  }

  sister_pair <- pair_list[[best_i]]
  sister_pair_sorted <- sort(sister_pair)
  species_outgroup <- setdiff(taxa, sister_pair)
  mrca_sister <- mrca_nodes[best_i]

  parent_clade <- sort(get_descendant_tips(tree, mrca_all))
  descendant_clade <- sort(get_descendant_tips(tree, mrca_sister))

  data.frame(
    triplet = triplet_string,
    taxon1 = taxa[1],
    taxon2 = taxa[2],
    taxon3 = taxa[3],
    species_tree_outgroup = species_outgroup,
    species_tree_sister_pair = paste(sister_pair_sorted, collapse = "__"),
    mrca_all_node = mrca_all,
    mrca_sister_node = mrca_sister,
    branch_id = paste0("N", mrca_all, "_to_N", mrca_sister),
    branch_parent_clade = paste(parent_clade, collapse = ";"),
    branch_descendant_clade = paste(descendant_clade, collapse = ";"),
    triplet_topology_ambiguous = ambiguous,
    stringsAsFactors = FALSE
  )
}

get_row_sister_pair <- function(triplet_string, row_outgroup) {
  taxa <- split_triplet(triplet_string)
  sister <- setdiff(taxa, row_outgroup)
  if (length(sister) != 2) return(c(NA_character_, NA_character_))
  sort(sister)
}

message("[3/8] Helper functions defined.")

###########################################################
# 4. Annotate each QuIBL row with species-tree information #
###########################################################

all_triplets <- unique(quibl$triplet)
triplet_info <- do.call(
  rbind,
  lapply(all_triplets, get_species_tree_triplet_info, tree = species_tree)
)

# Merge by triplet and restore original row order.
quibl_anno <- merge(quibl, triplet_info, by = "triplet", all.x = TRUE, sort = FALSE)
quibl_anno <- quibl_anno[order(quibl_anno$row_id_original), ]
rownames(quibl_anno) <- NULL

# Basic BIC-based model classification.
# deltaBIC < -10 means the two-distribution model is strongly preferred over ILS-only.
quibl_anno$deltaBIC <- quibl_anno$BIC2Dist - quibl_anno$BIC1Dist
quibl_anno$is_two_dist_strong <- quibl_anno$deltaBIC < (-BIC_THRESHOLD)
quibl_anno$is_two_dist_weak <- quibl_anno$deltaBIC >= (-BIC_THRESHOLD) & quibl_anno$deltaBIC < 0
quibl_anno$is_ILS_only_or_no_support <- quibl_anno$deltaBIC >= 0

# Concordant topology = the outgroup in this QuIBL row matches the outgroup implied
# by the species tree for this triplet.
quibl_anno$is_species_tree_topology <- quibl_anno$outgroup == quibl_anno$species_tree_outgroup
quibl_anno$is_discordant <- !quibl_anno$is_species_tree_topology

# For each QuIBL row, the two non-outgroup taxa are the sister pair in that gene-tree topology.
row_pairs <- t(mapply(get_row_sister_pair, quibl_anno$triplet, quibl_anno$outgroup))
quibl_anno$row_sister_tax1 <- row_pairs[, 1]
quibl_anno$row_sister_tax2 <- row_pairs[, 2]
quibl_anno$row_sister_pair <- paste(quibl_anno$row_sister_tax1, quibl_anno$row_sister_tax2, sep = "__")

# Number of loci/gene trees represented by each triplet. For your current file,
# each triplet should sum to 3973 gene trees.
counts_by_triplet <- tapply(quibl_anno$count, quibl_anno$triplet, sum)
if (length(unique(counts_by_triplet)) == 1) {
  N_LOCI <- as.numeric(unique(counts_by_triplet))
} else {
  warning("Different triplets have different total counts. Using the mean as N_LOCI for fraction calculations.")
  N_LOCI <- mean(counts_by_triplet)
}

# Important interpretation:
# mixprop2 is NOT directly a whole-genome introgression fraction.
# For a topology, putative introgressed locus count = mixprop2 * count.
# Relative to all loci in a triplet: mixprop2 * count / N_LOCI.
# For manuscript interpretation, only discordant topologies should be counted as candidate introgression.
quibl_anno$topology_locus_fraction <- quibl_anno$count / N_LOCI
quibl_anno$candidate_intro_loci_count_all_discordant <- ifelse(
  quibl_anno$is_discordant,
  quibl_anno$mixprop2 * quibl_anno$count,
  0
)
quibl_anno$candidate_intro_loci_count_sig <- ifelse(
  quibl_anno$is_discordant & quibl_anno$is_two_dist_strong,
  quibl_anno$mixprop2 * quibl_anno$count,
  0
)
quibl_anno$candidate_intro_fraction_all_loci_all_discordant <- quibl_anno$candidate_intro_loci_count_all_discordant / N_LOCI
quibl_anno$candidate_intro_fraction_all_loci_sig <- quibl_anno$candidate_intro_loci_count_sig / N_LOCI

quibl_anno$interpretation <- ifelse(
  quibl_anno$is_species_tree_topology,
  "species_tree_concordant_topology_not_counted_as_introgression",
  ifelse(
    quibl_anno$is_two_dist_strong,
    "discordant_topology_two_dist_supported_candidate_introgression",
    ifelse(
      quibl_anno$is_two_dist_weak,
      "discordant_topology_weak_two_dist_support_not_strong",
      "discordant_topology_ILS_only_or_no_two_dist_support"
    )
  )
)

write.csv(quibl_anno, file.path(OUT_DIR, "01_QuIBL_row_annotated.csv"), row.names = FALSE)
message("[4/8] Annotated QuIBL row table written.")

############################################
# 5. Triplet-level summary                  #
############################################

make_triplet_summary_one <- function(df) {
  disc <- df[df$is_discordant, , drop = FALSE]
  sig_disc <- df[df$is_discordant & df$is_two_dist_strong, , drop = FALSE]

  discordant_loci_count <- sum(disc$count)
  candidate_count_all <- sum(disc$mixprop2 * disc$count)
  candidate_count_sig <- sum(sig_disc$mixprop2 * sig_disc$count)

  top_row <- sig_disc[order(sig_disc$candidate_intro_fraction_all_loci_sig, decreasing = TRUE), , drop = FALSE]
  if (nrow(top_row) == 0) top_row <- disc[order(disc$candidate_intro_fraction_all_loci_all_discordant, decreasing = TRUE), , drop = FALSE]

  data.frame(
    triplet = df$triplet[1],
    species_tree_outgroup = df$species_tree_outgroup[1],
    species_tree_sister_pair = df$species_tree_sister_pair[1],
    branch_id = df$branch_id[1],
    branch_descendant_clade = df$branch_descendant_clade[1],
    total_loci = sum(df$count),
    discordant_loci_count = discordant_loci_count,
    discordant_loci_fraction = discordant_loci_count / N_LOCI,
    n_discordant_topologies = nrow(disc),
    n_sig_discordant_topologies = nrow(sig_disc),
    candidate_intro_loci_count_all_discordant = candidate_count_all,
    candidate_intro_fraction_all_loci_all_discordant = candidate_count_all / N_LOCI,
    candidate_intro_loci_count_sig = candidate_count_sig,
    candidate_intro_fraction_all_loci_sig = candidate_count_sig / N_LOCI,
    candidate_intro_fraction_discordant_loci_sig = ifelse(discordant_loci_count > 0, candidate_count_sig / discordant_loci_count, NA_real_),
    min_deltaBIC_discordant = ifelse(nrow(disc) > 0, min(disc$deltaBIC), NA_real_),
    top_candidate_outgroup = ifelse(nrow(top_row) > 0, top_row$outgroup[1], NA_character_),
    top_candidate_sister_pair = ifelse(nrow(top_row) > 0, top_row$row_sister_pair[1], NA_character_),
    top_candidate_mixprop2 = ifelse(nrow(top_row) > 0, top_row$mixprop2[1], NA_real_),
    top_candidate_count = ifelse(nrow(top_row) > 0, top_row$count[1], NA_real_),
    top_candidate_deltaBIC = ifelse(nrow(top_row) > 0, top_row$deltaBIC[1], NA_real_),
    stringsAsFactors = FALSE
  )
}

triplet_summary <- do.call(
  rbind,
  lapply(split(quibl_anno, quibl_anno$triplet), make_triplet_summary_one)
)
triplet_summary <- triplet_summary[order(triplet_summary$candidate_intro_fraction_all_loci_sig, decreasing = TRUE), ]
write.csv(triplet_summary, file.path(OUT_DIR, "02_QuIBL_triplet_summary.csv"), row.names = FALSE)
message("[5/8] Triplet-level summary written.")

############################################
# 6. Branch-level summary                   #
############################################

# This section is designed for the reviewer criticism about non-independent triplets.
# Many triplets share the same internal branch on the species tree. Therefore, we
# summarize by branch_id rather than simply reporting the proportion of significant
# triplet rows as if they were independent.

make_branch_summary_one <- function(df) {
  disc <- df[df$is_discordant, , drop = FALSE]
  sig_disc <- df[df$is_discordant & df$is_two_dist_strong, , drop = FALSE]

  data.frame(
    branch_id = df$branch_id[1],
    mrca_all_node = df$mrca_all_node[1],
    mrca_sister_node = df$mrca_sister_node[1],
    branch_parent_clade = df$branch_parent_clade[1],
    branch_descendant_clade = df$branch_descendant_clade[1],
    n_triplets_on_branch = length(unique(df$triplet)),
    n_rows_on_branch = nrow(df),
    n_discordant_rows = nrow(disc),
    n_sig_discordant_rows = nrow(sig_disc),
    prop_sig_discordant_rows = ifelse(nrow(disc) > 0, nrow(sig_disc) / nrow(disc), NA_real_),
    mean_candidate_intro_fraction_sig = mean(df$candidate_intro_fraction_all_loci_sig, na.rm = TRUE),
    median_candidate_intro_fraction_sig = median(df$candidate_intro_fraction_all_loci_sig, na.rm = TRUE),
    max_candidate_intro_fraction_sig = max(df$candidate_intro_fraction_all_loci_sig, na.rm = TRUE),
    mean_mixprop2_sig_discordant = ifelse(nrow(sig_disc) > 0, mean(sig_disc$mixprop2, na.rm = TRUE), NA_real_),
    median_mixprop2_sig_discordant = ifelse(nrow(sig_disc) > 0, median(sig_disc$mixprop2, na.rm = TRUE), NA_real_),
    min_deltaBIC_discordant = ifelse(nrow(disc) > 0, min(disc$deltaBIC, na.rm = TRUE), NA_real_),
    stringsAsFactors = FALSE
  )
}

branch_summary <- do.call(
  rbind,
  lapply(split(quibl_anno, quibl_anno$branch_id), make_branch_summary_one)
)
branch_summary <- branch_summary[order(branch_summary$max_candidate_intro_fraction_sig, decreasing = TRUE), ]
write.csv(branch_summary, file.path(OUT_DIR, "03_QuIBL_branch_summary_nonindependence_aware.csv"), row.names = FALSE)
message("[6/8] Branch-level summary written.")

############################################
# 7. Pairwise summary and heatmap matrix    #
############################################

# Pairwise summary follows the idea in the quiblR tutorial:
# for discordant topologies, the two non-outgroup taxa form the focal pair.
# Here we report both all-discordant and strong-BIC-filtered values.

pair_data <- quibl_anno[quibl_anno$is_discordant, , drop = FALSE]
pair_data$pair_tax1 <- pair_data$row_sister_tax1
pair_data$pair_tax2 <- pair_data$row_sister_tax2
pair_data$pair_key <- paste(pair_data$pair_tax1, pair_data$pair_tax2, sep = "__")

make_pair_summary_one <- function(df) {
  sig <- df[df$is_two_dist_strong, , drop = FALSE]
  data.frame(
    pair_tax1 = df$pair_tax1[1],
    pair_tax2 = df$pair_tax2[1],
    pair_key = df$pair_key[1],
    n_tests = nrow(df),
    n_sig_tests = nrow(sig),
    prop_sig_tests = nrow(sig) / nrow(df),
    mean_candidate_intro_fraction_all_discordant = mean(df$candidate_intro_fraction_all_loci_all_discordant, na.rm = TRUE),
    mean_candidate_intro_fraction_sig = mean(df$candidate_intro_fraction_all_loci_sig, na.rm = TRUE),
    median_candidate_intro_fraction_sig = median(df$candidate_intro_fraction_all_loci_sig, na.rm = TRUE),
    max_candidate_intro_fraction_sig = max(df$candidate_intro_fraction_all_loci_sig, na.rm = TRUE),
    mean_mixprop2_sig = ifelse(nrow(sig) > 0, mean(sig$mixprop2, na.rm = TRUE), NA_real_),
    min_deltaBIC = min(df$deltaBIC, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

pair_summary <- do.call(
  rbind,
  lapply(split(pair_data, pair_data$pair_key), make_pair_summary_one)
)
pair_summary <- pair_summary[order(pair_summary$mean_candidate_intro_fraction_sig, decreasing = TRUE), ]
write.csv(pair_summary, file.path(OUT_DIR, "04_QuIBL_pairwise_summary.csv"), row.names = FALSE)

# Matrix for plotting. Use the order of the rooted species tree, excluding the total outgroup.
taxa_order <- species_tree$tip.label
if (TOTAL_OUTGROUP %in% taxa_order) taxa_order <- taxa_order[taxa_order != TOTAL_OUTGROUP]
# Keep only taxa that actually occur in QuIBL triplets.
quibl_taxa <- sort(unique(unlist(strsplit(unique(quibl_anno$triplet), "_", fixed = TRUE))))
taxa_order <- taxa_order[taxa_order %in% quibl_taxa]

pair_matrix <- matrix(NA_real_, nrow = length(taxa_order), ncol = length(taxa_order), dimnames = list(taxa_order, taxa_order))
for (i in seq_len(nrow(pair_summary))) {
  a <- pair_summary$pair_tax1[i]
  b <- pair_summary$pair_tax2[i]
  v <- pair_summary$mean_candidate_intro_fraction_sig[i]
  if (a %in% taxa_order && b %in% taxa_order) {
    pair_matrix[a, b] <- v
    pair_matrix[b, a] <- v
  }
}
diag(pair_matrix) <- NA_real_
write.csv(pair_matrix, file.path(OUT_DIR, "05_QuIBL_pairwise_matrix_mean_sig.csv"), row.names = TRUE)
message("[7/8] Pairwise summary and matrix written.")

############################################
# 8. Basic plots                            #
############################################

if (HAS_GGPLOT2) {
  library(ggplot2)

  # 8.1 Pairwise heatmap
  plot_df <- expand.grid(tax1 = taxa_order, tax2 = taxa_order, stringsAsFactors = FALSE)
  plot_df$value <- mapply(function(a, b) pair_matrix[a, b], plot_df$tax1, plot_df$tax2)
  plot_df$tax1 <- factor(plot_df$tax1, levels = taxa_order)
  plot_df$tax2 <- factor(plot_df$tax2, levels = rev(taxa_order))

  p_heat <- ggplot(plot_df, aes(x = tax1, y = tax2, fill = value)) +
    geom_tile(color = "grey85") +
    scale_fill_gradient(low = "white", high = "red", na.value = "grey95", name = "Mean candidate\nintrogression\nfraction") +
    labs(x = NULL, y = NULL, title = "QuIBL pairwise candidate introgression summary") +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      panel.grid = element_blank()
    )
  ggsave(file.path(OUT_DIR, "06_pairwise_heatmap_mean_sig.pdf"), p_heat, width = 7.5, height = 6.5)
  ggsave(file.path(OUT_DIR, "06_pairwise_heatmap_mean_sig.png"), p_heat, width = 7.5, height = 6.5, dpi = 300)

  # 8.2 Triplet-level candidate introgression fraction distribution
  p_trip <- ggplot(triplet_summary, aes(x = candidate_intro_fraction_all_loci_sig)) +
    geom_histogram(bins = 40, color = "white") +
    theme_bw() +
    labs(
      x = "Candidate introgression fraction among all loci, per triplet, strong BIC only",
      y = "Number of triplets",
      title = "Distribution of QuIBL candidate introgression signal across triplets"
    )
  ggsave(file.path(OUT_DIR, "07_triplet_candidate_intro_fraction_histogram.pdf"), p_trip, width = 7.5, height = 5)
  ggsave(file.path(OUT_DIR, "07_triplet_candidate_intro_fraction_histogram.png"), p_trip, width = 7.5, height = 5, dpi = 300)

  # 8.3 Branch-level top signals
  top_branch <- branch_summary[order(branch_summary$max_candidate_intro_fraction_sig, decreasing = TRUE), ]
  top_branch <- head(top_branch, 20)
  top_branch$branch_label <- factor(top_branch$branch_id, levels = rev(top_branch$branch_id))
  p_branch <- ggplot(top_branch, aes(x = branch_label, y = max_candidate_intro_fraction_sig)) +
    geom_col() +
    coord_flip() +
    theme_bw() +
    labs(
      x = "Species-tree branch ID",
      y = "Maximum candidate introgression fraction, strong BIC only",
      title = "Top QuIBL signals summarized by shared species-tree branches"
    )
  ggsave(file.path(OUT_DIR, "08_branch_top20_candidate_intro_fraction.pdf"), p_branch, width = 8, height = 5.5)
  ggsave(file.path(OUT_DIR, "08_branch_top20_candidate_intro_fraction.png"), p_branch, width = 8, height = 5.5, dpi = 300)

  # 8.4 Delta BIC distribution for discordant topologies
  p_bic <- ggplot(quibl_anno[quibl_anno$is_discordant, ], aes(x = deltaBIC)) +
    geom_histogram(bins = 60, color = "white") +
    geom_vline(xintercept = -BIC_THRESHOLD, linetype = "dashed") +
    theme_bw() +
    labs(
      x = "deltaBIC = BIC2Dist - BIC1Dist",
      y = "Number of discordant topology rows",
      title = "BIC support for two-distribution model in discordant topologies"
    )
  ggsave(file.path(OUT_DIR, "09_deltaBIC_discordant_histogram.pdf"), p_bic, width = 7.5, height = 5)
  ggsave(file.path(OUT_DIR, "09_deltaBIC_discordant_histogram.png"), p_bic, width = 7.5, height = 5, dpi = 300)

  message("[8/8] Basic plots written.")
} else {
  message("[8/8] ggplot2 not installed; skipped PDF/PNG plots. CSV tables were still written.")
}

#########################################################
# 9. Basic consistency check with the original gene tree #
#########################################################

# This does not affect the main QuIBL summary. It only checks whether the number
# of trees in 3973_singcopy_gene(2).tree agrees with the count totals in QuIBL.
message("Reading gene trees for a simple count check. This may take a short while...")
gene_trees <- ape::read.tree(GENE_TREE_FILE)
N_GENE_TREES <- length(gene_trees)

check_summary <- data.frame(
  item = c(
    "number_of_species_tree_tips",
    "number_of_quibl_rows",
    "number_of_quibl_triplets",
    "loci_per_triplet_from_quibl_count_sum",
    "number_of_gene_trees_in_original_file",
    "BIC_threshold_used_deltaBIC_less_than"
  ),
  value = c(
    length(species_tree$tip.label),
    nrow(quibl_anno),
    length(unique(quibl_anno$triplet)),
    N_LOCI,
    N_GENE_TREES,
    paste0("-", BIC_THRESHOLD)
  ),
  stringsAsFactors = FALSE
)
write.csv(check_summary, file.path(OUT_DIR, "00_analysis_check_summary.csv"), row.names = FALSE)

if (N_GENE_TREES != N_LOCI) {
  warning(
    paste0(
      "The original gene tree file contains ", N_GENE_TREES,
      " trees, but QuIBL count totals indicate ", N_LOCI,
      " loci per triplet. Please check whether the files match."
    )
  )
}

##########################################
# 10. Optional quiblR diagnostic section  #
##########################################

if (RUN_OPTIONAL_QUIBLR_DIAGNOSTIC) {
  if (!requireNamespace("quiblR", quietly = TRUE)) {
    warning("RUN_OPTIONAL_QUIBLR_DIAGNOSTIC is TRUE, but package quiblR is not installed. Skipping optional diagnostic.")
  } else {
    library(quiblR)

    # Pick the strongest significant discordant row for model-fit inspection.
    cand <- quibl_anno[quibl_anno$is_discordant & quibl_anno$is_two_dist_strong, , drop = FALSE]
    cand <- cand[order(cand$candidate_intro_fraction_all_loci_sig, decreasing = TRUE), , drop = FALSE]

    if (nrow(cand) > 0) {
      target_triplet <- cand$triplet[1]
      target_outgroup <- cand$outgroup[1]
      message("Optional quiblR diagnostic for triplet = ", target_triplet, ", outgroup = ", target_outgroup)

      # Use quiblR to extract per-locus branch-length stats.
      # Depending on quiblR version, read_csv_quibl may or may not be necessary;
      # here we reuse the already annotated QuIBL table but keep only original columns.
      quibl_for_quiblR <- quibl_anno[, required_cols]
      locus_stats <- quiblR::getPerLocusStats(
        quiblOutput = quibl_for_quiblR,
        trip = target_triplet,
        treeList = gene_trees,
        overallOut = TOTAL_OUTGROUP
      )
      write.csv(locus_stats, file.path(OUT_DIR, "10_optional_quiblR_perLocusStats_top_candidate.csv"), row.names = FALSE)

      if (HAS_GGPLOT2) {
        p_loc <- ggplot(locus_stats[locus_stats$out == target_outgroup, ], aes(x = branchLength)) +
          geom_histogram(bins = 80, color = "white") +
          theme_bw() +
          labs(
            x = "Internal branch length",
            y = "Number of loci",
            title = paste0("Per-locus branch length: ", target_triplet, ", outgroup = ", target_outgroup)
          )
        ggsave(file.path(OUT_DIR, "10_optional_quiblR_branch_length_hist_top_candidate.pdf"), p_loc, width = 7.5, height = 5)
      }
    }
  }
}

##########################################
# 11. Print concise summary to terminal   #
##########################################

cat("\n================ QuIBL analysis finished ================\n")
cat("Output directory: ", OUT_DIR, "\n", sep = "")
cat("Species tree tips: ", length(species_tree$tip.label), "\n", sep = "")
cat("QuIBL rows: ", nrow(quibl_anno), "\n", sep = "")
cat("QuIBL triplets: ", length(unique(quibl_anno$triplet)), "\n", sep = "")
cat("Loci per triplet from QuIBL count sum: ", N_LOCI, "\n", sep = "")
cat("Original gene trees read: ", N_GENE_TREES, "\n", sep = "")
cat("Discordant topology rows: ", sum(quibl_anno$is_discordant), "\n", sep = "")
cat("Strong BIC-supported discordant rows: ", sum(quibl_anno$is_discordant & quibl_anno$is_two_dist_strong), "\n", sep = "")
cat("\nTop 10 triplets by candidate_intro_fraction_all_loci_sig:\n")
print(head(triplet_summary[, c(
  "triplet",
  "branch_id",
  "candidate_intro_fraction_all_loci_sig",
  "candidate_intro_fraction_discordant_loci_sig",
  "top_candidate_outgroup",
  "top_candidate_sister_pair",
  "top_candidate_mixprop2",
  "top_candidate_deltaBIC"
)], 10), row.names = FALSE)
cat("=========================================================\n")
