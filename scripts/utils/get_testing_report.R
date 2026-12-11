#!/usr/bin/env Rscript

library(tidyverse) |> suppressMessages()

# get all seqtab and track_analysis files
test_files <- list.files(
    path = ".",
    pattern = "_track_analysis\\.tsv$|_seqtab\\.rds$",
    recursive = TRUE,
    full.names = TRUE
)

names <-
    basename(test_files) |>
    str_remove("_track.*$|_seqtab.*$") |>
    unique()

rds_files <-
    test_files[str_detect(test_files, "01_errors-output\\/.*_seqtab\\.rds$")] |>
    set_names(names)

track_files <-
    test_files[str_detect(test_files, "01_errors-output\\/.*_track_analysis\\.tsv$")] |>
    set_names(names)

n_asvs <-
    rds_files |>
    map(readRDS) |>
    map(
        ~ tibble(
            nasvs = ncol(.x),
            nsamples = nrow(.x),
            total_reads = sum(.x)
        )
    ) |>
    list_rbind(names_to = "run")

reads_kept <-
    track_files |>
    map(read_tsv, show_col_types = FALSE) |>
    map(
        ~ tibble(
            mean_reads_kept = round(mean(.x$diff.total), 2),
            median_reads_kept = round(median(.x$diff.total), 2)
        )
    ) |>
    list_rbind(names_to = "run")

testing_report <-
    n_asvs |>
    left_join(reads_kept, by = "run")


base_dir <-
    dirname(dirname(test_files[1]))

testing_report |>
    write_tsv(str_c(base_dir, "/testing_report.tsv"))
