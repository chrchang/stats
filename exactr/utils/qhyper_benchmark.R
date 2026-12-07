#!/usr/bin/env Rscript
.script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(.script_dir, "common.R"))

description <- "This collects benchmark results for exactr::qhyper() and stats::qhyper(), with
m = floor(N * row_prop), n = N - m, and k = floor(N * col_prop) for
N = 2^e - 1.  stats::qhyper() takes O(k) time, so it is skipped for
N >= 2^max_stats_exp."

qhyper_benchmark <- function(ab, ac, q, pow2s, num_trials_per_pow2, upper, max_stats_exp) {
  warmup <- exactr::qhyper(0.5, 2, 2, 2)
  warmup <- stats::qhyper(0.5, 2, 2, 2)
  for (pow2 in pow2s) {
    N <- 2^pow2 - 1
    m <- floor(N * ac)
    n <- N - m
    k <- floor(N * ab)
    secs_base <- seconds_per_iter(function() exactr::qhyper(q, m, n, k, lower.tail = !upper), num_trials_per_pow2)
    print_str <- paste0("N=(2^", pow2, ")-1: base=", format_g3(secs_base))
    if (pow2 < max_stats_exp) {
      secs_stats <- seconds_per_iter(function() stats::qhyper(q, m, n, k, lower.tail = !upper), num_trials_per_pow2)
      print_str <- paste0(print_str, "  stats=", format_g3(secs_stats))
    }
    cat(print_str, " sec/iter\n", sep = "")
  }
}

main <- function() {
  cmd_args <- parse_commandline_args(description, list(
    list(short = "r", long = "row-prop", type = "numeric", default = 0.3,
         help = "Proportion of total drawn (k / N)."),
    list(short = "c", long = "col-prop", type = "numeric", default = 0.5,
         help = "Proportion of total that is white (m / N)."),
    list(short = "q", long = "quantile", type = "numeric", default = 0.5,
         help = "Target probability to invert."),
    list(short = "e", long = "exps", type = "string", default = "5,15,25,35,50",
         help = "Test N=2**<these values> - 1."),
    list(short = "n", long = "number", type = "integer", default = 100L,
         help = "Number of trials per power-of-2 tier."),
    list(short = "u", long = "upper", type = "flag",
         help = "Test lower.tail=FALSE."),
    list(short = "m", long = "max-stats-exp", type = "integer", default = 26L,
         help = "Skip stats::qhyper() for N >= 2**<this value>.")))
  qhyper_benchmark(cmd_args$row_prop,
                   cmd_args$col_prop,
                   cmd_args$quantile,
                   parse_range_string(cmd_args$exps),
                   cmd_args$number,
                   cmd_args$upper,
                   cmd_args$max_stats_exp)
}

main()
