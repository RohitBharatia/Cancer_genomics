# Mutational signature analysis with MutationalPatterns
# (course slides "Exercise: head and neck cancer" / "example signatures", slides 9-11)
# Run via Snakemake (rule mutational_signatures); paths come from the `snakemake` object.
#
# To develop interactively, set these instead of using `snakemake@...`:
#   vcf <- "results/annotation/prioritization/AD2881_PASS.vcf.gz"; sample <- "AD2881"

log <- file(snakemake@log[[1]], open = "wt")
sink(log); sink(log, type = "message")

suppressPackageStartupMessages({
  library(MutationalPatterns)
  library(tidyverse)
})

sample  <- snakemake@wildcards[["sample"]]
vcf     <- snakemake@input[["vcf"]]
out     <- snakemake@output
p       <- snakemake@params
genome  <- p[["genome"]]
library(genome, character.only = TRUE)
set.seed(p[["seed"]])

save_plot <- function(plot, path, w = 10, h = 5) {
  ggsave(path, plot, width = w, height = h, dpi = 150)
}

# --- 1. Load the VCF (slide 9) -----------------------------------------------
# predefined_dbs_mbs = TRUE: neighbouring SNVs are NOT merged into DBS/MBS,
# so only the SNVs as called in the VCF are loaded.
grl <- read_vcfs_as_granges(vcf, sample, genome = genome, type = "snv", predefined_dbs_mbs = TRUE)
n_snv <- length(grl[[1]])
message(sample, ": ", n_snv, " SNVs")
if (n_snv < 50) warning("Only ", n_snv, " SNVs: signature fits are not reliable.")

# --- 2. 96-channel profile (slides 9-10) -------------------------------------
mut_mat <- mut_matrix(vcf_list = grl, ref_genome = genome)
write_tsv(as_tibble(mut_mat, rownames = "context"), out[["matrix"]])
save_plot(plot_96_profile(mut_mat), out[["profile"]], w = 12, h = 4)

# --- 3. Known signatures: COSMIC v3.2, GRCh38 (slide 10) ---------------------
signatures <- get_known_signatures(muttype = "snv", source = "COSMIC_v3.2",
                                   genome = p[["cosmic_genome"]])
# get_known_signatures() has no row names -> borrow them from the 96-channel matrix (slide 11)
rownames(signatures) <- rownames(mut_mat)

# --- 4. Default vs strict fit (slide 10) -------------------------------------
fit_default <- fit_to_signatures(mut_mat, signatures)
fit_strict  <- fit_to_signatures_strict(mut_mat, signatures,
                                        max_delta = p[["max_delta"]])$fit_res

to_pct <- function(contribution) 100 * contribution[, 1] / sum(contribution[, 1])

contrib <- tibble(
  signature   = colnames(signatures),
  default_pct = to_pct(fit_default$contribution)[colnames(signatures)],
  strict_pct  = to_pct(fit_strict$contribution)[colnames(signatures)]
) %>%
  mutate(across(ends_with("_pct"), ~ replace_na(.x, 0))) %>%
  filter(default_pct > 0 | strict_pct > 0) %>%
  arrange(desc(strict_pct), desc(default_pct))
stopifnot("No signature with contribution > 0 - check signature names" = nrow(contrib) > 0)
write_tsv(contrib, out[["contrib_tsv"]])

cos_rec <- function(fit) cos_sim_matrix(mut_mat, fit$reconstructed)[1, 1]
comparison <- tibble(
  method          = c("default", "strict"),
  n_sig_over_10pc = c(sum(contrib$default_pct > 10), sum(contrib$strict_pct > 10)),
  n_sig_nonzero   = c(sum(contrib$default_pct > 0), sum(contrib$strict_pct > 0)),
  cosine_original_vs_reconstructed = c(cos_rec(fit_default), cos_rec(fit_strict))
)
write_tsv(comparison, out[["comparison"]])
print(comparison)

# side-by-side contribution plot (signatures > 0 in either fit)
both <- cbind(default = fit_default$contribution[contrib$signature, 1],
              strict  = fit_strict$contribution[contrib$signature, 1])
rownames(both) <- contrib$signature
save_plot(plot_contribution(both, mode = "relative", coord_flip = TRUE),
          out[["contribution"]], w = 8, h = 4)

# original vs reconstructed for both fits
save_plot(plot_compare_profiles(mut_mat[, 1], fit_default$reconstructed[, 1],
                                profile_names = c("Original", "Default fit")),
          out[["reconstructed_default"]], w = 12, h = 6)
save_plot(plot_compare_profiles(mut_mat[, 1], fit_strict$reconstructed[, 1],
                                profile_names = c("Original", "Strict fit")),
          out[["reconstructed_strict"]], w = 12, h = 6)

# --- 5. Profiles of the top two strict signatures (slide 11) -----------------
top2 <- contrib %>% filter(strict_pct > 0) %>% slice_head(n = 2) %>% pull(signature)
if (length(top2) == 2) {
  message("Top strict signatures: ", paste(top2, collapse = ", "),
          " | cosine similarity between them: ",
          round(cos_sim(signatures[, top2[1]], signatures[, top2[2]]), 3))
  save_plot(plot_compare_profiles(signatures[, top2[1]], signatures[, top2[2]],
                                  profile_names = top2),
            out[["top2"]], w = 12, h = 6)
} else {
  save_plot(ggplot() + annotate("text", x = 0, y = 0,
                                label = "Strict fit found fewer than 2 signatures") +
              theme_void(), out[["top2"]])
}

# --- 6. Bootstrapped strict fit: stability (slide 11) ------------------------
boots <- fit_to_signatures_bootstrapped(mut_mat, signatures,
                                        n_boots = p[["n_boots"]],
                                        method = "strict",
                                        max_delta = p[["max_delta"]])
write_tsv(as_tibble(boots, rownames = "bootstrap"), out[["bootstrap_tsv"]])
save_plot(plot_bootstrapped_contribution(boots, mode = "relative", plot_type = "jitter"),
          out[["bootstrap"]], w = 10, h = 5)