library(tidyverse)
library(tidyplots)

setwd("/home/luolintao/C2-Github-Rep/S5-chrY-GATK/1-判断男女/R")

df_qc <- read_tsv('../output/result/1-sex-check/sex_qc.tsv')

df_qc |>
  tidyplot(
    x = sex,
    y = Y_A_ratio,
    color = sex,
  ) |>
  add_boxplot() |>
  adjust_x_axis_title('Sex') |>
  adjust_y_axis_title('The retion of chrY vs autosome')  |>
  save_plot('../output/figure/1-sex-check/sex_check_Y_A_ratio.pdf')
