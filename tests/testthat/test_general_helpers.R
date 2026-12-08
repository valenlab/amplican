library(amplican)
library(testthat)
context("general helper functions")

config <- read.csv(system.file("extdata", "config.csv", package="amplican"),
                   stringsAsFactors = FALSE)
events <- read.csv(system.file("extdata", "results", "alignments",
                               "raw_events.csv", package="amplican"),
                   stringsAsFactors = FALSE)

test_that("amplicanMap works correctly", {
  events <- amplicanMap(
    GenomicRanges::GRanges(events[events$seqnames == "ID_1",]), config)
  expect_equal(GenomicRanges::start(events)[1], 42)
  expect_equal(GenomicRanges::end(events)[1], 61)
  expect_type(events$type, "character")
})

test_that("cigarsToEvents extracts mismatches, deletions and insertions", {
  skip_if_not_installed("cigarillo")
  events <- cigarsToEvents(
    cigars = c("1=1X1I1=1D1=", "5="), aln_pos_start = c(1L, 1L),
    query_seq = c("ACTGA", "AAAAA"), ref = c("AAGTA", "AAAAA"),
    read_id = c(23, 24), mapq = c(40, 50), seqnames = c("test", "test"),
    strands = c("+", "-"), counts = c(2L, 3L)
  )
  expected <- data.frame(
    start = c(2L, 4L, 3L), originally = c("", "T", ""),
    replacement = c("C", "", "T"), type = c("mismatch", "deletion", "insertion"),
    read_id = 23, score = 40, counts = 2L
  )
  expect_identical(eventTable(events)[names(expected)], expected)
})
