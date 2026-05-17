# Generating Dataset (with genetic distance matrices including internal nodes)
library(ape)
suppressPackageStartupMessages({
  if (requireNamespace("devtools", quietly = TRUE) &&
      file.exists("DESCRIPTION")) {
    devtools::load_all(".", quiet = TRUE)
  } else {
    library(SiPhyNetwork)
  }
})

set.seed(82589933)

inheritance.fxn <- make.beta.draw(10, 10)
hybrid_proportions <- c(0.5, 0.25, 0.25)

ssa_nets <- sim.bdh.taxa.ssa(
  n = 7, numbsim = 20,
  lambda = 1, mu = 0.2,
  nu = 0.20, hybprops = hybrid_proportions,
  hyb.inher.fxn = inheritance.fxn
)
ssa_net <- ssa_nets[[20]]

gsa_nets <- sim.bdh.taxa.gsa(
  m = 30, n = 7, numbsim = 20,
  lambda = 1, mu = 0.6,
  nu = 0.3, hybprops = hybrid_proportions,
  hyb.inher.fxn = inheritance.fxn
)
gsa_net <- gsa_nets[[19]]

age_nets <- sim.bdh.age(
  age = 2, numbsim = 20,
  lambda = 1, mu = 0.2,
  nu = 0.25, hybprops = hybrid_proportions,
  hyb.inher.fxn = inheritance.fxn
)
age_net <- age_nets[[8]]

is_valid_net <- function(phy) {
  is.list(phy) && "phylo" %in% class(phy)
}

extract_dists <- function(nets) {
  lapply(nets, function(phy) {
    if (is_valid_net(phy) && !is.null(phy$dists)) phy$dists else NULL
  })
}

safe_write_net <- function(phy) {
  if (!is_valid_net(phy)) {
    return(NA_character_)
  }
  tryCatch(write.net(phy, file = ""), error = function(e) NA_character_)
}

ssa_dists <- extract_dists(ssa_nets)
gsa_dists <- extract_dists(gsa_nets)
age_dists <- extract_dists(age_nets)

out_dir <- "SiPhyNetwork_dataset"
dir.create(out_dir, showWarnings = FALSE)

saveRDS(ssa_nets, file.path(out_dir, "ssa_nets.rds"))
saveRDS(gsa_nets, file.path(out_dir, "gsa_nets.rds"))
saveRDS(age_nets, file.path(out_dir, "age_nets.rds"))
saveRDS(ssa_dists, file.path(out_dir, "ssa_dists.rds"))
saveRDS(gsa_dists, file.path(out_dir, "gsa_dists.rds"))
saveRDS(age_dists, file.path(out_dir, "age_dists.rds"))

write_dists_csv <- function(dists_list, prefix, out_dir) {
  dist_dir <- file.path(out_dir, paste0(prefix, "_dists_csv"))
  dir.create(dist_dir, showWarnings = FALSE)
  for (i in seq_along(dists_list)) {
  dmat <- dists_list[[i]]
  if (!is.null(dmat)) {
    write.csv(dmat, file.path(dist_dir, paste0(prefix, "_net_", i, "_dists.csv")))
  }
  }
}

write_dists_csv(ssa_dists, "ssa", out_dir)
write_dists_csv(gsa_dists, "gsa", out_dir)
write_dists_csv(age_dists, "age", out_dir)

write_newick_with_dists <- function(nets, dists_list, prefix, path) {
  f <- file(path, open = "w")
  on.exit(close(f), add = TRUE)
  for (i in seq_along(nets)) {
    net_string <- safe_write_net(nets[[i]])
    d <- dists_list[[i]]
    dist_note <- if (is.null(d)) "NA" else paste0(nrow(d), "x", ncol(d))
    status <- if (is.na(net_string)) "FAILED" else "OK"
    line <- if (is.na(net_string)) {
      paste0(prefix, "_net_", i, "\t", status, "\t# dists:", dist_note)
    } else {
      paste0(prefix, "_net_", i, "\t", net_string, "\t# dists:", dist_note)
    }
    writeLines(line, f)
  }
}

write_newick_with_dists(
  ssa_nets, ssa_dists, "ssa",
  file.path(out_dir, "ssa_nets_extended_newick.txt")
)
write_newick_with_dists(
  gsa_nets, gsa_dists, "gsa",
  file.path(out_dir, "gsa_nets_extended_newick.txt")
)
write_newick_with_dists(
  age_nets, age_dists, "age",
  file.path(out_dir, "age_nets_extended_newick.txt")
)

cat("Done.\n")
cat("Example SSA net 20 tips:", length(ssa_net$tip.label), "\n")
cat("Example SSA dists dim:", paste(dim(ssa_dists[[20]]), collapse = " x "), "\n")
cat("Output directory:", normalizePath(out_dir), "\n")
