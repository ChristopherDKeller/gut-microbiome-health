# Sample-size experiment (docs/decisions.md D7), controls only.
#
# Question: how much does a network change just because it is built from
# fewer samples? Build SPIEC-EASI (MB) networks with NetCoMi from
#   - all controls ("full"), and
#   - K random subsamples of controls, each as large as the case group.
# Then compare edge sets (signed Jaccard) and global properties:
#   - subsample vs. full     -> effect of sample size
#   - subsample vs. subsample -> noise floor at the case group's size.
# A case-vs-control difference is only meaningful if it exceeds this noise.
#
# Cases are deliberately NOT used here (only their count), so the design is
# fixed before any case network is looked at.
#
# Input:  data/networks/icw/<cohort>/<level>/{counts,samples}.tsv  (icw/network_input.py)
# Output: results/icw/sample_size/<cohort>/<level>/
#   networks.tsv  one row per network: n samples, edges, density, modularity, ...
#   edges.tsv     all edges: network, from, to, weight
#   jaccard.tsv   pairwise signed edge-set Jaccard index between networks
#   summary.txt   human-readable: full network vs. average of the subsamples
#                 (both from icw/networks/summarize_sample_size.R; can be re-run on its own)
#
# Run (repo root):
#   mamba run -n agp-netcomi Rscript icw/networks/sample_size.R --cohort depression --level genus

suppressMessages({
  library(optparse)
  library(NetCoMi)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--cohort", default = "depression"),
  make_option("--level", default = "genus", help = "asv or genus (see icw/network_input.py)"),
  make_option("--k", type = "integer", default = 10, help = "number of subsamples"),
  make_option("--nlambda", type = "integer", default = 20),
  make_option("--reps", type = "integer", default = 20, help = "StARS subsamples"),
  # ncores > 1 fails in SpiecEasi 1.1.2 / pulsar: 'object sparseiCov of mode
  # function was not found' in the parallel workers (2026-11-25). Keep 1.
  make_option("--cores", type = "integer", default = 1),
  make_option("--seed", type = "integer", default = 42)
)))

in_dir <- file.path("data/networks/icw", opt$cohort, opt$level)
out_dir <- file.path("results/icw/sample_size", opt$cohort, opt$level)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

counts <- as.matrix(read.delim(file.path(in_dir, "counts.tsv"), row.names = 1, check.names = FALSE))
samples <- read.delim(file.path(in_dir, "samples.tsv"), colClasses = "character")

controls <- samples$sample_name[samples$group == "control"]
n_case <- sum(samples$group == "case")
cat(sprintf("%d features | %d controls | subsample size = %d cases | k = %d\n",
            ncol(counts), length(controls), n_case, opt$k))

# ------------------------------------------------------------
# Networks
# ------------------------------------------------------------
build <- function(sample_ids, seed) {
  start <- Sys.time()
  net <- netConstruct(
    counts[sample_ids, ],
    measure = "spieceasi",
    measurePar = list(method = "mb", nlambda = opt$nlambda,
                      pulsar.params = list(rep.num = opt$reps, ncores = opt$cores)),
    sparsMethod = "none",  # SPIEC-EASI selects sparsity itself (StARS)
    verbose = 0, seed = seed
  )
  props <- netAnalyze(net, verbose = 0)$globalProps
  adj <- net$adjaMat1
  idx <- which(upper.tri(adj) & adj != 0, arr.ind = TRUE)
  edges <- data.frame(from = rownames(adj)[idx[, 1]], to = colnames(adj)[idx[, 2]],
                      weight = net$assoMat1[idx])
  list(edges = edges,
       info = data.frame(n_samples = length(sample_ids), n_edges = nrow(edges),
                         positive_edge_pct = props$pep1, density = props$density1,
                         modularity = props$modularity1, clustering = props$clustCoef1,
                         seconds = round(as.numeric(Sys.time() - start, units = "secs"), 1)))
}

set.seed(opt$seed)
designs <- c(list(full = controls),
             setNames(lapply(seq_len(opt$k), function(i) sample(controls, n_case)),
                      sprintf("sub_%02d", seq_len(opt$k))))

results <- list()
for (name in names(designs)) {
  cat(sprintf("  %-7s n = %4d ... ", name, length(designs[[name]])))
  results[[name]] <- build(designs[[name]], seed = opt$seed)
  cat(sprintf("%d edges (%.0f s)\n", results[[name]]$info$n_edges, results[[name]]$info$seconds))
}

# ------------------------------------------------------------
# Outputs
# ------------------------------------------------------------
networks <- do.call(rbind, lapply(names(results), function(n) cbind(network = n, results[[n]]$info)))
edges <- do.call(rbind, lapply(names(results), function(n) {
  e <- results[[n]]$edges
  if (nrow(e)) cbind(network = n, e) else NULL
}))

write.table(networks, file.path(out_dir, "networks.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(edges, file.path(out_dir, "edges.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# Signed Jaccard (jaccard.tsv) and human-readable summary (summary.txt)
source("icw/networks/summarize_sample_size.R")
cat("\n")
summarize_sample_size(out_dir, title = sprintf("%s / %s", opt$cohort, opt$level))
cat("\nSaved to", out_dir, "\n")
