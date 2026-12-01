# Human-readable summary of a sample-size experiment (icw/networks/sample_size.R):
# full control network vs. the average of the size-matched subsample networks.
#
# Reads networks.tsv and edges.tsv from
#   results/icw/sample_size/<cohort>/<level>/
# writes jaccard.tsv and summary.txt there and prints the summary.
#
# Edges are compared SIGNED: an edge counts as shared only if it connects the
# same two features with the same sign in both networks. An edge that flips
# from positive to negative is a different association, not a shared one.
#
# Called automatically at the end of sample_size.R. Can also be run on its own
# for existing results (no networks are rebuilt):
#   mamba run -n agp-netcomi Rscript icw/networks/summarize_sample_size.R --cohort depression --level genus

# Signed edge key: "from to +" / "from to -"
edge_key <- function(edges) paste(edges$from, edges$to, ifelse(edges$weight > 0, "+", "-"))

# Pairwise signed Jaccard index of edge sets between all networks
edge_jaccard <- function(edges, network_names) {
  keys <- lapply(setNames(network_names, network_names),
                 function(n) edge_key(edges[edges$network == n, ]))
  pairs <- t(combn(network_names, 2))
  jaccard <- data.frame(
    a = pairs[, 1], b = pairs[, 2],
    jaccard = apply(pairs, 1, function(p) {
      x <- keys[[p[1]]]; y <- keys[[p[2]]]
      u <- length(union(x, y)); if (u == 0) NA else length(intersect(x, y)) / u
    })
  )
  jaccard$comparison <- ifelse(jaccard$a == "full" | jaccard$b == "full",
                               "subsample vs full", "subsample vs subsample")
  jaccard
}

summarize_sample_size <- function(out_dir, title = out_dir) {
  networks <- read.delim(file.path(out_dir, "networks.tsv"))
  edges <- read.delim(file.path(out_dir, "edges.tsv"))
  jaccard <- edge_jaccard(edges, networks$network)
  write.table(jaccard, file.path(out_dir, "jaccard.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

  full <- networks[networks$network == "full", ]
  subs <- networks[networks$network != "full", ]
  k <- nrow(subs)

  metrics <- c(n_samples = "samples", n_edges = "edges", positive_edge_pct = "positive edges (%)",
               density = "density", modularity = "modularity", clustering = "clustering coefficient")
  digits <- c(n_samples = 0, n_edges = 0, positive_edge_pct = 1, density = 3, modularity = 2, clustering = 2)
  fmt <- function(x, d) formatC(x, format = "f", digits = d, big.mark = ",")

  # ASCII only (+/-, -) so the columns line up in any terminal
  rows <- sapply(names(metrics), function(m) {
    x <- subs[[m]]; d <- digits[[m]]
    sprintf("%-24s %8s   %8s +/- %-7s %-17s %8.2f",
            metrics[[m]], fmt(full[[m]], d), fmt(mean(x), d), fmt(sd(x), d),
            sprintf("(%s - %s)", fmt(min(x), d), fmt(max(x), d)), mean(x) / full[[m]])
  })
  header <- sprintf("%-24s %8s   %-37s %8s", "", "full", "subsamples: mean +/- SD (min - max)", "sub/full")

  jac <- function(cmp) {
    x <- jaccard$jaccard[jaccard$comparison == cmp]
    sprintf("mean %.3f (min %.3f, max %.3f)", mean(x), min(x), max(x))
  }

  edges$key <- edge_key(edges)
  full_keys <- unique(edges$key[edges$network == "full"])
  sub_edges <- edges[edges$network != "full", ]
  per_sub <- split(sub_edges$key, sub_edges$network)
  recovered <- sapply(per_sub, function(x) length(intersect(x, full_keys)) / length(full_keys))
  in_full <- sapply(per_sub, function(x) length(intersect(x, full_keys)) / length(x))
  times_found <- table(sub_edges$key)
  stable_cut <- ceiling(0.8 * k)

  lines <- c(
    sprintf("Sample-size experiment: %s", title),
    sprintf("Full control network (n = %s) vs. %d random control subsamples (n = %s each, = case-group size)",
            fmt(full$n_samples, 0), k, fmt(subs$n_samples[1], 0)),
    "",
    "Global properties",
    header,
    rows,
    "",
    "Edge overlap (signed Jaccard index: same features AND same sign)",
    sprintf("  subsample vs. full:                    %s", jac("subsample vs full")),
    sprintf("  subsample vs. subsample (noise floor): %s", jac("subsample vs subsample")),
    "",
    "Edge stability (signed)",
    sprintf("  full-network edges found per subsample: mean %.0f%%", 100 * mean(recovered)),
    sprintf("  subsample edges also in the full network: mean %.0f%%", 100 * mean(in_full)),
    sprintf("  distinct subsample edges: %d; found in >= %d of %d subsamples: %d; in only one: %d",
            length(times_found), stable_cut, k, sum(times_found >= stable_cut), sum(times_found == 1))
  )

  writeLines(lines, file.path(out_dir, "summary.txt"))
  cat(lines, sep = "\n")
  invisible(lines)
}

if (sys.nframe() == 0) {  # run as a script, not sourced
  suppressMessages(library(optparse))
  opt <- parse_args(OptionParser(option_list = list(
    make_option("--cohort", default = "depression"),
    make_option("--level", default = "genus")
  )))
  summarize_sample_size(file.path("results/icw/sample_size", opt$cohort, opt$level),
                        title = sprintf("%s / %s", opt$cohort, opt$level))
}
