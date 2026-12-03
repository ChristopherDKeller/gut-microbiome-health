# Build SPIEC-EASI networks (MB, StARS) with NetCoMi (docs/decisions.md D7, D11).
#
# Networks (--networks, comma-separated):
#   all_controls  all controls
#   groups        random control groups without shared people, each as large as the
#                 case group (control_group in samples.tsv). Single groups: group_01, ...
#   shuffled      all controls, every feature shuffled between people: removes real
#                 associations but keeps the zeros
# The comparison is done by icw/networks/compare.py.
#
# Networks that already exist are skipped, so a run can be stopped and continued.
# If the input or the settings have changed, the script stops; --overwrite deletes
# all existing networks of this cohort and level and starts again.
#
# Input:  data/networks/icw/<cohort>/<level>/{counts,samples}.tsv  (icw/network_input.py)
# Output: results/icw/<cohort>/<level>/spiec_easi/
#   networks.tsv  one row per network: samples, edges, density, modularity, ..., settings
#   edges.tsv     all edges: network, from, to, weight
#   run.log       console output
#
# Run (repo root, ~2 min per network):
#   mamba run -n agp-netcomi Rscript icw/networks/spiec_easi.R --cohort depression --level asv

suppressMessages({
  library(optparse)
  library(NetCoMi)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--cohort", default = "depression"),
  make_option("--level", default = "asv", help = "asv or genus (see icw/network_input.py)"),
  make_option("--networks", default = "all_controls,groups,shuffled"),
  make_option("--overwrite", action = "store_true", default = FALSE),
  make_option("--nlambda", type = "integer", default = 20),
  make_option("--reps", type = "integer", default = 20, help = "StARS subsamples"),
  # ncores > 1 fails in SpiecEasi 1.1.2 / pulsar: 'object sparseiCov of mode
  # function was not found' in the parallel workers (2026-11-25). Keep 1.
  make_option("--cores", type = "integer", default = 1),
  make_option("--seed", type = "integer", default = 42)
)))

in_dir <- file.path("data/networks/icw", opt$cohort, opt$level)
out_dir <- file.path("results/icw", opt$cohort, opt$level, "spiec_easi")
networks_file <- file.path(out_dir, "networks.tsv")
edges_file <- file.path(out_dir, "edges.tsv")

# ------------------------------------------------------------
# Input: one count matrix per network
# ------------------------------------------------------------
counts <- as.matrix(read.delim(file.path(in_dir, "counts.tsv"), row.names = 1, check.names = FALSE))
samples <- read.delim(file.path(in_dir, "samples.tsv"), colClasses = "character")
controls <- counts[samples$sample_name[samples$group == "control"], ]

group_numbers <- sort(as.integer(setdiff(samples$control_group, "")))
group_names <- sprintf("group_%02d", group_numbers)
requested <- strsplit(opt$networks, ",")[[1]]
requested <- unlist(lapply(requested, function(n) if (n == "groups") group_names else n))
unknown <- setdiff(requested, c("all_controls", "shuffled", group_names))
if (length(unknown)) stop("Unknown networks: ", paste(unknown, collapse = ", "))

network_counts <- function(name) {
  if (name == "all_controls") return(controls)
  if (name == "shuffled") {
    set.seed(opt$seed)
    shuffled <- apply(controls, 2, sample)  # every feature separately
    rownames(shuffled) <- rownames(controls)
    return(shuffled)
  }
  counts[samples$sample_name[samples$control_group == group_numbers[match(name, group_names)]], ]
}

# ------------------------------------------------------------
# Existing networks
# ------------------------------------------------------------
checksum <- substr(tools::md5sum(file.path(in_dir, c("counts.tsv", "samples.tsv"))), 1, 8)
settings <- sprintf("nlambda=%d reps=%d seed=%d counts=%s samples=%s",
                    opt$nlambda, opt$reps, opt$seed, checksum[1], checksum[2])

if (opt$overwrite) unlink(out_dir, recursive = TRUE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
networks <- if (file.exists(networks_file)) read.delim(networks_file)
edges <- if (file.exists(edges_file)) read.delim(edges_file)
if (any(networks$settings != settings)) {
  stop("The existing networks were built from other input or settings:\n  ", networks$settings[1],
       "\nnow:\n  ", settings, "\nUse --overwrite to delete them and start again.")
}

# ------------------------------------------------------------
# Networks
# ------------------------------------------------------------
build <- function(x) {
  start <- Sys.time()
  net <- netConstruct(
    x,
    measure = "spieceasi",
    measurePar = list(method = "mb", nlambda = opt$nlambda,
                      pulsar.params = list(rep.num = opt$reps, ncores = opt$cores)),
    sparsMethod = "none",  # SPIEC-EASI selects sparsity itself (StARS)
    verbose = 0, seed = opt$seed
  )
  props <- netAnalyze(net, verbose = 0)$globalProps
  adj <- net$adjaMat1
  idx <- which(upper.tri(adj) & adj != 0, arr.ind = TRUE)
  edges <- data.frame(from = rownames(adj)[idx[, 1]], to = colnames(adj)[idx[, 2]],
                      weight = net$assoMat1[idx])
  list(edges = edges,
       info = data.frame(n_samples = nrow(x), n_edges = nrow(edges),
                         positive_edge_pct = props$pep1, density = props$density1,
                         modularity = props$modularity1, clustering = props$clustCoef1,
                         seconds = round(as.numeric(Sys.time() - start, units = "secs"), 1),
                         settings = settings))
}

save_table <- function(x, path) write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)

sink(file.path(out_dir, "run.log"), append = TRUE, split = TRUE)
cat(sprintf("%s | %s / %s | %d features | %d controls | %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"),
            opt$cohort, opt$level, ncol(counts), nrow(controls), settings))
for (name in requested) {
  if (name %in% networks$network) {
    cat(sprintf("  %-12s exists, skipped\n", name))
    next
  }
  x <- network_counts(name)
  cat(sprintf("  %-12s n = %4d ... ", name, nrow(x)))
  result <- build(x)
  # Saved after every network; edges first, so a listed network always has its edges
  if (nrow(result$edges)) edges <- rbind(edges[edges$network != name, ], cbind(network = name, result$edges))
  networks <- rbind(networks, cbind(network = name, result$info))
  save_table(edges, edges_file)
  save_table(networks, networks_file)
  cat(sprintf("%d edges (%.0f s)\n", result$info$n_edges, result$info$seconds))
}
cat("Saved to", out_dir, "\n")
sink()
