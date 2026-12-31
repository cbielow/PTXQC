context("fcn_MQalign.R (MBR metrics)")

## one Raw file with genuine identifications of several types (all except 'MULTI-MATCH' are genuine) and transfers
mbrData = function()
{
  d = data.frame(fc.raw.file = "file A",
                 modified.sequence = c("_P1_", "_P1_",        "_P2_",     "_P2_",        "_P3_",        "_P4_",       "_P5_",         "_P5_"),
                 type = c(             "MSMS", "MULTI-MATCH", "ISO-MSMS", "MULTI-MATCH", "MULTI-MATCH", "MULTI-MSMS", "MULTI-SECPEP", "MULTI-MSMS"),
                 calibrated.retention.time = c(10, 20, 30, 30.1, 40, 50, 60, 60.2),
                 charge = 2)
  d$id = seq_len(nrow(d)) - 1
  d$is.transferred = (d$type == "MULTI-MATCH")
  d
}

test_that("idTransferCheck uses all genuine identifications, not only 'MULTI-MSMS'", {
  d = mbrData()
  r = PTXQC:::idTransferCheck(d)
  r = r[order(r$seq_charge), ]
  ## P1: 'MSMS' + transfer, 10 min apart; P2: 'ISO-MSMS' + transfer, 0.1 min apart; P3: a single transfer (no group)
  expect_equal(r$rtdiff_mixed[r$seq_charge %in% c("_P1__2", "_P2__2")], c(10, 0.1))
  ## P5: 'MULTI-SECPEP' + 'MULTI-MSMS' is a genuine group
  expect_equal(r$rtdiff_genuine[r$seq_charge == "_P5__2"], 0.2, tolerance = 1e-6)
  ## in-group tolerance of 0.5 min: P2 is in-group, P1 is out-group
  w = PTXQC:::inMatchWindow(r, data.frame(fc.raw.file = "file A", median = 0.5))
  expect_equal(w$withinRT_mixed, 0.5)
})

test_that("peakSegmentation counts transfers as 'single' only if there is no genuine identification of any type", {
  d = mbrData()
  r = PTXQC:::peakSegmentation(d)
  ## groups with a transfer: P1 (2 peaks), P2 (2 peaks), P3 (1 peak, the only single) --> 1/5
  ## (previously, 'MSMS' and 'ISO-MSMS' were ignored, i.e. all three transfers were single)
  expect_equal(r$single.matched, 0.2)
})

test_that("MBR functions work without any 'MULTI-MSMS' identifications (e.g. SILAC or timsTOF data)", {
  d = mbrData()
  d$type[d$type == "MULTI-MSMS"] = "ISO-MSMS"
  expect_silent(PTXQC:::idTransferCheck(d))
  expect_silent(PTXQC:::peakSegmentation(d))
  ## ... but they need transfers and genuine identifications
  expect_error(PTXQC:::idTransferCheck(d[d$is.transferred, ]), "evidence types missing")
  expect_error(PTXQC:::peakSegmentation(d[!d$is.transferred, ]), "evidence types missing")
})

test_that("RT Peak Width ignores the placeholder retention length of type 'MSMS'", {
  d = data.frame(fc.raw.file = "file A", retention.time = seq(10, 100, length.out = 40),
                 retention.length = rep(c(0.3, 1), each = 20), type = rep(c("MULTI-MSMS", "MSMS"), each = 20))
  m = PTXQC:::qcMetric_EVD_RTPeakWidth$new()
  m$setData(d)
  expect_equal(m$outData[["avg_peak_width"]]$median, 0.3)
})
