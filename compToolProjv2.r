# Do reef-associated fishes differ in morphology and evolutionary optima
# from non-reef-associated fishes?
#
# Analyses : PGLS (phylolm) and hOUwie (OUwie)
# Morphology: FishShapes v1 (Price et al., 2022)  -> "FishShapesv1.csv"
# Ecology   : FishBase (rfishbase)
# Phylogeny : Fish Tree of Life (fishtree)

#  If using conda environment, run this first to install packages
#  install.packages(c("fishtree", "dplyr", "tidyr", "caper", "phytools", "geiger", "ape", "ggplot2", "remotes", "phylolm"))

#  If not using conda environment, you'll need these, too
#  remotes::install_github("thej022214/OUwie")
#  install.packages("rfishbase")

#Code References
#https://github.com/thej022214/OUwie/tree/master/vignettes
#https://github.com/ropensci/rfishbase
#https://github.com/jonchang/fishtree
#https://github.com/lamho86/phylolm

library(dplyr)
library(tidyr)
library(ggplot2)
library(ape)
library(phytools)
library(geiger)
library(rfishbase)
library(fishtree)
library(caper)
library(OUwie)
library(phylolm)

  select    <- dplyr::select
  filter    <- dplyr::filter
  rename    <- dplyr::rename
  mutate    <- dplyr::mutate
  summarize <- dplyr::summarize

# User settings ─────────────────────────────────────────────────────────────
data_file      <- "FishShapesv1.csv"
out_dir        <- "Output"
RUN_HOUWIE     <- TRUE      # FALSE = reload saved hOUwie fits from disk
N_SIM          <- 100       # hOUwie simulations per likelihood evaluation
ALPHA          <- 0.05      # PGLS significance level
DISCRETE_MODEL <- "ER"      # discrete transition model for reef <-> non-reef
RESCALE_AFTER_MATCH <- FALSE  # TRUE = re-center/scale after pruning to the tree

dir.create(out_dir)

# ── Column names in FishShapesv1.csv ───────────────────────────────────────
col_map <- c(
  species            = "Tree_name",
  standard_length    = "Standard_length",
  body_depth         = "Max_body_depth",
  fish_width         = "Max_fish_width",
  lower_jaw_length   = "Lower_jaw_length",
  mouth_width        = "Mouth_width",
  head_depth         = "Head_depth",
  caudal_ped_depth   = "Min_caudalpeduncle_depth",
  caudal_ped_width   = "Min_caudalpeduncle_width"
)
trait_names <- setdiff(names(col_map), "species")

# ── Plot theme and palette ─────
plot_theme <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          strip.text       = element_text(face = "bold"),
          legend.position  = "bottom")
}
fg_palette <- c("0" = "#4C78A8", "1" = "#E4572E")   # 0 = non-reef, 1 = reef

state_labels <- c("0" = "Non-reef", "1" = "Reef")

# ══ 1. LOAD DATA ═════════════════════════════════════════════════════

fish_raw <- read.csv(data_file, stringsAsFactors = FALSE)

missing_cols <- setdiff(col_map, names(fish_raw))

# Clean, filter, and format names
fish_ind <- fish_raw %>%
  rename(all_of(col_map)) %>%
  select(species, all_of(trait_names)) %>%
  mutate(species = gsub(" ", "_", trimws(species))) %>%
  filter(if_all(all_of(trait_names), ~ !is.na(.x) & .x > 0))

# Print number of individuals and species
cat("Individuals:", nrow(fish_ind),
    "| Species:", n_distinct(fish_ind$species), "\n")

# ══ 2. STANDARDIZE DATA  ═════════════════════════════════════════════
# Log-shape ratio: log(trait / sqrt(HeadDepth * LowerJawLength)), per individual.

fish_lsr <- fish_ind %>%
  mutate(size = sqrt(head_depth * lower_jaw_length)) %>%
  mutate(across(all_of(trait_names), ~ log(.x / size), .names = "{.col}")) %>%
  select(-size)

# Species means of log-shape ratios
species_means <- fish_lsr %>%
  group_by(species) %>%
  summarize(across(all_of(trait_names), mean), n_ind = n(), .groups = "drop")

# Center and scale
scale_traits <- function(df) {
  df %>% mutate(across(all_of(trait_names), ~ as.numeric(scale(.x))))
}
species_scaled <- scale_traits(species_means)

# ══ 3. REEF / NON-REEF CLASSIFICATION (FishBase) ══════════════════════════════
# 0 = non-reef-associated, 1 = reef-associated (marine species only)
fb_species <- gsub("_", " ", species_scaled$species)

# Scrape fishbase for habitat classification
fb <- rfishbase::species(fb_species,
                         fields = c("Species", "DemersPelag", "Saltwater"))
# Filter
reef_class <- fb %>%
  filter(!is.na(DemersPelag), as.logical(Saltwater)) %>%
  mutate(species = gsub(" ", "_", Species),
         reef    = as.integer(grepl("reef", DemersPelag, ignore.case = TRUE))) %>%
  distinct(species, .keep_all = TRUE) %>%
  select(species, habitat = DemersPelag, reef)

# Print number of reef-associated and non-reef associated
cat("Marine species with classification:", nrow(reef_class),
    "| reef:", sum(reef_class$reef == 1),
    "| non-reef:", sum(reef_class$reef == 0), "\n")

trait_data <- species_scaled %>%
  inner_join(reef_class, by = "species")

# ══ 4. MATCH SPECIES TO THE FISH TREE OF LIFE ═════════════════════════════════

full_tree <- fishtree::fishtree_phylogeny()          # time-calibrated chronogram

shared <- intersect(full_tree$tip.label, trait_data$species)
cat("Species shared between data and tree:", length(shared), "\n")

# Prune tree
tree <- ape::keep.tip(full_tree, shared)
if (!ape::is.ultrametric(tree)) tree <- phytools::force.ultrametric(tree, method = "extend")

dat <- trait_data %>%
  filter(species %in% tree$tip.label) %>%
  slice(match(tree$tip.label, species))               # same order as tree tips

if (RESCALE_AFTER_MATCH) dat <- scale_traits(dat)

# Stop if tree and data do not match
stopifnot(identical(dat$species, tree$tip.label))
chk <- geiger::name.check(tree, data.frame(row.names = dat$species))
print(chk)

# Save cleaned data file with habitat and pruned tree
write.csv(dat, file.path(out_dir, "reefMorphologyMatched.csv"), row.names = FALSE)
ape::write.tree(tree, file.path(out_dir, "reefPrunedTree.tre"))

# ══ 5. PLOT TREE WITH TIPS COLORED BY REEF STATUS ═════════════════════════════
# To check and make sure data matching makes sense
tip_cols <- unname(fg_palette[as.character(dat$reef)])

pdf(file.path(out_dir, "reefTreePlot.pdf"), width = 9, height = 9)
plot(tree, type = "fan", show.tip.label = FALSE, edge.width = 0.3,
     no.margin = TRUE)
ape::tiplabels(pch = 16, col = tip_cols, cex = 0.35, offset = 2)
legend("bottomleft", legend = state_labels, pch = 16,
       col = fg_palette[names(state_labels)], bty = "n", cex = 1.1)
dev.off()

# ══ 6. PGLS: DOES REEF ASSOCIATION PREDICT MORPHOLOGY? ════════════════════════
# Predictor: reef (0/1). Responses: each trait. lambda = "ML". alpha = 0.05.

dat_df <- as.data.frame(dat)
rownames(dat_df) <- dat_df$species   # phylolm matches on rownames

# Run pgls, loop over each trait
pgls_results <- lapply(trait_names, function(tr) {
  fit <- tryCatch(
    phylolm(as.formula(paste(tr, "~ reef")), data = dat_df,
            phy = tree, model = "lambda"),
    error = function(e) { message("PGLS failed for ", tr, ": ", e$message); NULL }
  )
  if (is.null(fit)) return(NULL)
  sm <- summary(fit)
  cf <- sm$coefficients
  data.frame(
    trait    = tr,
    estimate = cf["reef", "Estimate"],
    std_err  = cf["reef", "StdErr"],
    ci_low   = cf["reef", "Estimate"] - 1.96 * cf["reef", "StdErr"],
    ci_high  = cf["reef", "Estimate"] + 1.96 * cf["reef", "StdErr"],
    t_value  = cf["reef", "t.value"],
    p_value  = cf["reef", "p.value"],
    lambda   = fit$optpar,
    r2       = sm$r.squared,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

if (nrow(pgls_results) == 0) stop("All PGLS fits failed; check messages above.")

# Adjust p-values
pgls_results <- pgls_results %>%
  mutate(p_adj_fdr = p.adjust(p_value, method = "BH"),
         significant = p_value < ALPHA)

# Save results as .csv file
print(pgls_results)
write.csv(pgls_results, file.path(out_dir, "pglsResults.csv"), row.names = FALSE)

# Plot: reef effect (reef vs non-reef) on each scaled trait
pgls_plot <- ggplot(pgls_results,
                    aes(x = estimate, y = reorder(trait, estimate),
                        colour = significant)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = ci_low, xmax = ci_high), size = 0.6) +
  scale_colour_manual(values = c("TRUE" = unname(fg_palette["1"]),
                                 "FALSE" = "grey60"),
                      name = paste0("p < ", ALPHA)) +
  labs(x = "PGLS coefficient for reef association (scaled log-shape ratio, ± 95% CI)",
       y = NULL, title = "Morphological differences: reef vs non-reef") +
  plot_theme()

ggsave(file.path(out_dir, "pglsEffects.pdf"), pgls_plot, width = 7, height = 5)

# ══ 7. hOUwie: DO REEF AND NON-REEF LINEAGES HAVE DIFFERENT OPTIMA? ═══════════
# hOUwie fits one continuous trait at a time, so we loop over traits.
#
# Model set (per trait), character-dependent only (rate.cat = 1, null.model = FALSE):
#   OU1 : one optimum shared by reef and non-reef lineages
#   OUM : a separate optimum for each reef status
#   OU1 vs OUM -> do reef and non-reef lineages have different optima?

model_grid <- data.frame(continuous_model = c("OU1", "OUM"),
                         design           = "CD",
                         rate_cat         = 1,
                         null_model       = FALSE,
                         stringsAsFactors = FALSE)

# Fit model over all traits for OU1 and OUM
fit_houwie <- function(trait, continuous_model, rate_cat, null_model) {
  df <- data.frame(species = dat$species,
                   reg     = dat$reef,
                   x       = dat[[trait]])
  tryCatch(
    OUwie::hOUwie(phy              = tree,
                  data             = df,
                  rate.cat         = rate_cat,
                  discrete_model   = DISCRETE_MODEL,
                  continuous_model = continuous_model,
                  null.model       = null_model,
                  nSim             = N_SIM),
    error = function(e) {
      message("hOUwie failed: ", trait, " / ", continuous_model,
              " / rate.cat = ", rate_cat, ": ", e$message)
      NULL
    }
  )
}

houwie_file <- file.path(out_dir, "houwieFits.rds")

if (RUN_HOUWIE) {
  houwie_fits <- list()
  for (tr in trait_names) {
    for (i in seq_len(nrow(model_grid))) {
      key <- paste(tr, model_grid$continuous_model[i], model_grid$design[i], sep = "|")
      cat("Fitting", key, "...\n")
      houwie_fits[[key]] <- fit_houwie(tr,
                                       model_grid$continuous_model[i],
                                       model_grid$rate_cat[i],
                                       model_grid$null_model[i])
    }
    saveRDS(houwie_fits, houwie_file)   # checkpoint after each trait
  }
} else {
  houwie_fits <- readRDS(houwie_file)
  # Keep only OU1 / OUM fits in case the saved file came from the older full grid
  keep <- vapply(strsplit(names(houwie_fits), "\\|"),
                 function(p) p[2] %in% c("OU1", "OUM") && p[3] == "CD",
                 logical(1))
  houwie_fits <- houwie_fits[keep]
}

# ── Model comparison: AICc and BIC weights (OU1 vs OUM) ──────────────────────
n_tips <- length(tree$tip.label)

summarize_fit <- function(key, fit) {
  if (is.null(fit)) return(NULL)
  parts <- strsplit(key, "\\|")[[1]]
  lnl   <- fit$loglik
  k     <- (fit$AIC + 2 * lnl) / 2                 # number of free parameters
  aicc  <- if (!is.null(fit$AICc)) fit$AICc else fit$AIC + (2 * k * (k + 1)) / (n_tips - k - 1)
  bic   <- if (!is.null(fit$BIC))  fit$BIC  else -2 * lnl + k * log(n_tips)
  data.frame(trait = parts[1], continuous_model = parts[2], design = parts[3],
             lnL = lnl, k = k, AICc = aicc, BIC = bic)
}

# Build summary table
model_table <- bind_rows(Map(summarize_fit, names(houwie_fits), houwie_fits)) %>%
  mutate(model = paste(continuous_model, design, sep = "-")) %>%
  group_by(trait) %>%
  mutate(delta_AICc = AICc - min(AICc),
         w_AICc     = exp(-0.5 * delta_AICc) / sum(exp(-0.5 * delta_AICc)),
         delta_BIC  = BIC - min(BIC),
         w_BIC      = exp(-0.5 * delta_BIC) / sum(exp(-0.5 * delta_BIC))) %>%
  ungroup() %>%
  arrange(trait, AICc)

# Save results
print(model_table, n = Inf)
write.csv(model_table, file.path(out_dir, "houwieModelTable.csv"), row.names = FALSE)

# ── Hypothesis summary: OU1 vs OUM (lower AICc / BIC = better supported) ─────
hypothesis_tests <- model_table %>%
  select(trait, model, AICc, BIC) %>%
  pivot_wider(names_from = model, values_from = c(AICc, BIC)) %>%
  mutate(comparison     = "OU1-CD vs OUM-CD",
         delta_AICc_a_b = `AICc_OU1-CD` - `AICc_OUM-CD`,
         delta_BIC_a_b  = `BIC_OU1-CD`  - `BIC_OUM-CD`,
         favoured_AICc  = ifelse(delta_AICc_a_b < 0, "OU1 (shared optimum)",
                                 "OUM (reef-specific optima)"))
# delta < 0 favours OU1; delta > 0 favours OUM
print(hypothesis_tests)
write.csv(hypothesis_tests, file.path(out_dir, "houwieHypothesisTests.csv"),
          row.names = FALSE)

# ══ 8. PLOT RESULTS ═══════════════════════════════════════════════════════════

# (a) Model weights per trait
weights_long <- model_table %>%
  select(trait, model, AICc = w_AICc, BIC = w_BIC) %>%
  pivot_longer(c(AICc, BIC), names_to = "criterion", values_to = "weight")

weights_plot <- ggplot(weights_long, aes(x = model, y = weight, fill = model)) +
  geom_col() +
  facet_grid(trait ~ criterion) +
  scale_fill_manual(values = c("OU1-CD" = "grey60",
                               "OUM-CD" = unname(fg_palette["1"])),
                    name = "Model") +
  coord_flip() +
  labs(x = NULL, y = "Model weight",
       title = "hOUwie support: OU1 vs OUM (AICc and BIC weights)") +
  plot_theme(base_size = 10)

ggsave(file.path(out_dir, "houwieWeights.pdf"), weights_plot,
       width = 8, height = 10)

# (b) Estimated optima (theta) from the OUM fits
extract_theta <- function(key, fit) {
  if (is.null(fit)) return(NULL)
  parts <- strsplit(key, "\\|")[[1]]
  if (!(parts[2] == "OUM" && parts[3] == "CD")) return(NULL)
  sol <- as.data.frame(fit$solution)
  data.frame(trait = parts[1],
             state = colnames(sol),
             theta = as.numeric(sol["theta", ]),
             stringsAsFactors = FALSE)
}

theta_df <- bind_rows(Map(extract_theta, names(houwie_fits), houwie_fits))

if (nrow(theta_df) > 0) {
  # With rate.cat = 1 the two columns are the observed states in order:
  # first = non-reef (0), second = reef (1). Confirm against colnames(fit$solution).
  theta_df <- theta_df %>%
    group_by(trait) %>%
    mutate(habitat = factor(c("0", "1")[row_number()], levels = c("0", "1"))) %>%
    ungroup()
  
  theta_plot <- ggplot(theta_df, aes(x = theta, y = trait, colour = habitat)) +
    geom_point(size = 3) +
    geom_line(aes(group = trait), colour = "grey70") +
    scale_colour_manual(values = fg_palette, labels = state_labels,
                        name = "Habitat") +
    labs(x = "Estimated optimum (theta, scaled log-shape ratio)", y = NULL,
         title = "OUM optima: reef vs non-reef") +
    plot_theme()
  
  ggsave(file.path(out_dir, "houwieOptima.pdf"), theta_plot, width = 7, height = 5)
}

cat("\nDone. Outputs written to ./", out_dir, "\n", sep = "")
