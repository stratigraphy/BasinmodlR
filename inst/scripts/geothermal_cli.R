#!/usr/bin/env Rscript
# Usage: Rscript geothermal_cli.R config.json
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript geothermal_cli.R config.json")
}
suppressMessages(library(BasinmodlR))
s <- run_config(args[1])
print(s)
