context("MQDataReader.R")

test_that("readMQ marks all Match-between-runs transfers as 'MULTI-MATCH'", {
  ## MaxQuant 2.0 uses 'MULTI-MATCH-MSMS' for some transfers, and MaxQuant 2.8.1 leaves the type of transfers empty;
  ## any other type containing 'MATCH' (here: a made-up 'TIMS-MULTI-MATCH') is a transfer as well. All other types are genuine.
  f = tempfile(fileext = ".txt")
  writeLines(c("id\tRaw file\tType\tModified sequence\tMatch time difference",
               "0\tfile A\tMULTI-MSMS\t_PEPTIDEK_\t",
               "1\tfile A\tMSMS\t_PEPTIDER_\t",
               "2\tfile A\tISO-MSMS\t_PEPTIDEAK_\t",
               "3\tfile A\tMULTI-SECPEP\t_PEPTIDEAR_\t",
               "4\tfile A\tTIMS-MULTI-MSMS\t_PEPTIDEGK_\t",
               "5\tfile B\tMULTI-MATCH\t_PEPTIDEK_\t0.1",
               "6\tfile B\tMULTI-MATCH-MSMS\t_PEPTIDER_\t0.2",
               "7\tfile B\t\t_PEPTIDEK_\t-0.1",
               "8\tfile B\tTIMS-MULTI-MATCH\t_PEPTIDEGK_\t0.3"), f)
  expect_output(d <- PTXQC:::read.MQ(f, type = "ev"), "Setting type 'MULTI-MATCH' for 3 Match-between-runs transfers of type: MULTI-MATCH-MSMS, <empty>, TIMS-MULTI-MATCH")
  expect_equal(d$type, c("MULTI-MSMS", "MSMS", "ISO-MSMS", "MULTI-SECPEP", "TIMS-MULTI-MSMS", rep("MULTI-MATCH", 4)))
  unlink(f)
})
