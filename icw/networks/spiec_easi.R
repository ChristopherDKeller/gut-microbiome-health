# Build one SPIEC-EASI network (MB, StARS) with NetCoMi (docs/decisions.md D7, D11).
#
# --network:
#   all_controls  all controls
#   group_01 ...  random control groups without shared people, each as large as the
#                 case group (control_group in samples.tsv)
#   rest_01 ...   all controls except the people of group_01 ... (baseline, D17)
#   case          all cases
#   shuffled      all controls, every feature shuffled between people: removes real
#                 associations but keeps the zeros
# One network per call, so the workflow (icw/Snakefile) can build several at once:
# SpiecEasi itself fails with more than one core in this env. The comparison is
# done by icw/networks/compare.py.
#
# Input:  data/networks/icw/<cohort>/<level>/{counts,samples}.tsv  (icw/network_input.py)
# Output: results/icw/<cohort>/<level>/spiec_easi/
#   <network>.edges.tsv  from, to, weight
#   <network>.info.tsv   samples, edges, positive edges, density, modularity, clustering,
#                        chosen lambda and its step on the grid, seconds, settings
#
# Lambda: SPIEC-EASI tries --nlambda values from the largest lambda down to
# largest * --lambda-min-ratio (step 1 = largest
# lambda = sparsest network). StARS picks the densest network whose instability is
# below 0.05. "instability_next" is the value at the next denser step: if it is
# only just above 0.05, a finer grid would give a denser network.
#
# Run (repo root, ~2 min):
#   mamba run -n agp-netcomi Rscript icw/networks/spiec_easi.R --cohort depression --level asv --network group_01

suppressMessages({
  library(optparse)
  library(NetCoMi)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--cohort", default = "depression"),
  make_option("--level", default = "asv", help = "asv or genus (see icw/network_input.py)"),
  make_option("--network", default = "all_controls"),
  make_option("--nlambda", type = "integer", default = 20),
  make_option("--lambda-min-ratio", dest = "lambda_min_ratio", type = "double", default = 0.1,
              help = "smallest lambda / largest lambda (SpiecEasi default 1e-3)"),
  make_option("--reps", type = "integer", default = 20, help = "StARS subsamples"),
  make_option("--seed", type = "integer", default = 42)
)))

in_dir <- file.path("data/networks/icw", opt$cohort, opt$level)
out_dir <- file.path("results/icw", opt$cohort, opt$level, "spiec_easi")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Input
# ------------------------------------------------------------
counts <- as.matrix(read.delim(file.path(in_dir, "counts.tsv"), row.names = 1, check.names = FALSE))
samples <- read.delim(file.path(in_dir, "samples.tsv"), colClasses = "character")
controls <- counts[samples$sample_name[samples$group == "control"], ]

if (opt$network == "all_controls") {
  x <- controls
} else if (opt$network == "shuffled") {
  set.seed(opt$seed)
  x <- apply(controls, 2, sample)  # every feature separately
  rownames(x) <- rownames(controls)
} else if (opt$network == "case") {
  x <- counts[samples$sample_name[samples$group == "case"], ]
} else if (grepl("^(group|rest)_[0-9]+$", opt$network)) {
  number <- as.integer(sub("^(group|rest)_", "", opt$network))
  in_group <- samples$control_group == as.character(number)
  if (!any(in_group)) stop("No people in group ", number, " (see control_group in samples.tsv)")
  keep <- if (startsWith(opt$network, "group_")) in_group else samples$group == "control" & !in_group
  x <- counts[samples$sample_name[keep], ]
} else {
  stop("Unknown network: ", opt$network)
}

# ------------------------------------------------------------
# Network
# ------------------------------------------------------------
start <- Sys.time()
cat(sprintf("%s / %s / %s: %d people, %d features ... ", opt$cohort, opt$level, opt$network,
            nrow(x), ncol(x)))
net <- netConstruct(
  x,
  measure = "spieceasi",
  measurePar = list(method = "mb", nlambda = opt$nlambda,
                    lambda.min.ratio = opt$lambda_min_ratio,
                    pulsar.params = list(rep.num = opt$reps, ncores = 1)),
  sparsMethod = "none",  # SPIEC-EASI selects sparsity itself (StARS)
  verbose = 0, seed = opt$seed
)
fit <- net$measureOut1
step <- SpiecEasi::getOptInd(fit)
instability <- fit$select$stars$summary
adj <- net$adjaMat1
idx <- which(upper.tri(adj) & adj != 0, arr.ind = TRUE)
edges <- data.frame(from = rownames(adj)[idx[, 1]], to = colnames(adj)[idx[, 2]],
                    weight = net$assoMat1[idx])
# netAnalyze refuses an empty network (expected for the shuffled controls)
props <- if (nrow(edges) > 0) netAnalyze(net, verbose = 0)$globalProps else
  list(pep1 = NA, density1 = 0, modularity1 = NA, clustCoef1 = NA)
info <- data.frame(n_samples = nrow(x), n_edges = nrow(edges),
                   positive_edge_pct = props$pep1, density = props$density1,
                   modularity = props$modularity1, clustering = props$clustCoef1,
                   lambda = SpiecEasi::getOptLambda(fit), lambda_step = step,
                   instability = instability[step], instability_next = instability[step + 1],
                   seconds = round(as.numeric(Sys.time() - start, units = "secs"), 1),
                   nlambda = opt$nlambda,
                   lambda_min_ratio = opt$lambda_min_ratio, reps = opt$reps, seed = opt$seed)

save_table <- function(x, name) {
  write.table(x, file.path(out_dir, paste0(opt$network, name)), sep = "\t", row.names = FALSE, quote = FALSE)
}
save_table(edges, ".edges.tsv")
save_table(info, ".info.tsv")  # last, so an info file means the network is complete
cat(sprintf("%d edges, lambda %.3f = step %d of %d (%.0f s)\n",
            info$n_edges, info$lambda, step, opt$nlambda, info$seconds))
