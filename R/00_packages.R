suppressPackageStartupMessages({
  library(shiny)
  library(DT)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(patchwork)
  library(scales)
  if (requireNamespace("maps", quietly = TRUE)) {
    library(maps)
  }
})
