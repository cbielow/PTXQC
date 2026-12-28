context("MQDataReader.R")

test_that("readMQ marks all Match-between-runs transfers as 'MULTI-MATCH'", {
  ## MaxQuant 2.0 uses 'MULTI-MATCH-MSMS' for some transfers, and MaxQuant 2.8.1 leaves the type of transfers empty
  f = tempfile(fileext = ".txt")
  writeLines(c("id\tRaw file\tType\tModified sequence\tMatch time difference",
               "0\tfile A\tMULTI-MSMS\t_PEPTIDEK_\t",
               "1\tfile A\tMSMS\t_PEPTIDER_\t",
               "2\tfile B\tMULTI-MATCH\t_PEPTIDEK_\t0.1",
               "3\tfile B\tMULTI-MATCH-MSMS\t_PEPTIDER_\t0.2",
               "4\tfile B\t\t_PEPTIDEK_\t-0.1"), f)
  d = PTXQC:::read.MQ(f, type = "ev")
  expect_equal(d$type, c("MULTI-MSMS", "MSMS", "MULTI-MATCH", "MULTI-MATCH", "MULTI-MATCH"))
  unlink(f)
})
