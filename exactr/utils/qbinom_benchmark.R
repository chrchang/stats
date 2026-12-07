#!/usr/bin/env Rscript
.script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(.script_dir, "common.R"))

description <- "This collects benchmark results for exactr:::qbinom() and stats::qbinom()."

qbinom_benchmark <- function(prob, q, pow2s, num_trials_per_pow2, upper) {
  warmup <- exactr:::qbinom(0.5, 2, 0.5)
  warmup <- stats::qbinom(0.5, 2, 0.5)
  for (pow2 in pow2s) {
    n <- 2^pow2 - 1
    secs_base <- seconds_per_iter(function() exactr:::qbinom(q, n, prob, lower.tail = !upper), num_trials_per_pow2)
    secs_stats <- seconds_per_iter(function() stats::qbinom(q, n, prob, lower.tail = !upper), num_trials_per_pow2)
    cat("n=(2^", pow2, ")-1: base=", format_g3(secs_base), "  stats=", format_g3(secs_stats), " sec/iter\n", sep = "")
  }
}

main <- function() {
  cmd_args <- parse_commandline_args(description, list(
    list(short = "p", long = "succ-prob", type = "numeric", default = 0.5,
         help = "Binomial distribution success-probability to test."),
    list(short = "q", long = "quantile", type = "numeric", default = 0.5,
         help = "Target probability to invert."),
    list(short = "e", long = "exps", type = "string", default = "5,20,35,50",
         help = "Test n=2**<these values> - 1."),
    list(short = "n", long = "number", type = "integer", default = 1000L,
         help = "Number of trials per power-of-2 tier."),
    list(short = "u", long = "upper", type = "flag",
         help = "Test lower.tail=FALSE.")))
  qbinom_benchmark(cmd_args$succ_prob,
                   cmd_args$quantile,
                   parse_range_string(cmd_args$exps),
                   cmd_args$number,
                   cmd_args$upper)
}

main()
