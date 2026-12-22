library(PTXQC)
context("mzQC.R")

## two Raw files, as obtained from a FilenameMapper
raw_file_mapping = data.frame(from = c("my_run_01", "my_run_02"), to = c("run01", "run02"))

## avoid warnings about missing mqpar.xml (full file names are unknown)
meta_singleton = QCMetaFilenames$new() ## a singleton (reference semantics)
meta_singleton$data = data.frame(file = c("my_run_01.raw", "my_run_02.raw"),
                                 path = c("c:/data/my_run_01.raw", "c:/data/my_run_02.raw"),
                                 file_no_suffix = c("my_run_01", "my_run_02"),
                                 CV = "MS:1000563")

test_that("toMzQCList", {
  ## single values; NA and Inf values are skipped
  l = PTXQC:::toMzQCList("MS:4000060", factor(c("run01", "run02", "run03")), c(100, NA, Inf))
  expect_equal(names(l), "run01")
  expect_equal(l[[1]]$accession, "MS:4000060")
  expect_equal(l[[1]]$value, 100)

  ## n-tuples and table columns are JSON arrays, even if they have length 1
  l = c(PTXQC:::toMzQCList("MS:4000136", "run01", list(c(q1 = 1.5, q2 = 2, q3 = 3))),
        PTXQC:::toMzQCList("MS:4000215", "run01", list(list("MS:1003044" = 0L, "UO:0000191" = 1.0))))
  expect_equal(names(l), c("run01", "run01")) ## duplicate names are allowed
  json = sapply(l, function(m) as.character(m$toJSON(auto_unbox = TRUE))) ## as done by rmzqc::writeMZQC()
  expect_true(grepl('"value":[1.5,2,3]', json[1], fixed = TRUE))
  expect_true(grepl('"value":{"MS:1003044":[0],"UO:0000191":[1]}', json[2], fixed = TRUE))

  ## tables with invalid values are skipped
  expect_equal(length(PTXQC:::toMzQCList("MS:4000215", "run01", list(list("MS:1003044" = 0L, "UO:0000191" = NaN)))), 0)

  ## unknown CV terms are skipped with a warning
  expect_warning(l <- PTXQC:::toMzQCList("MS:4999999", "run01", 1))
  expect_equal(length(l), 0)
})


test_that("toMzQCList units", {
  ## unit is taken from the CV
  m = PTXQC:::toMzQCList("MS:4000060", "run01", 100)[[1]]
  expect_true(inherits(m$unit, "MzQCcvParameter"))
  expect_equal(m$unit$accession, "UO:0000189")
  expect_equal(m$unit$name, "count unit") ## a single name (UO terms are duplicated in rmzqc's CV dictionary)
  expect_true(grepl('"unit":{"accession":"UO:0000189","name":"count unit"}', as.character(m$toJSON(auto_unbox = TRUE)), fixed = TRUE))
  expect_equal(PTXQC:::toMzQCList("MS:4000178", "run01", 0.5)[[1]]$unit$accession, "UO:0000169") ## ppm
  expect_equal(PTXQC:::toMzQCList("MS:4000136", "run01", list(1:3))[[1]]$unit$accession, "UO:0000028") ## ms (n-tuple)

  ## tables have no unit (their columns do)
  expect_equal(length(PTXQC:::toMzQCList("MS:4000215", "run01", list(list("MS:1003044" = 0L, "UO:0000191" = 1.0)))[[1]]$unit), 0)

  ## alternative units in the CV (second or minute): no unit, unless given explicitly
  expect_equal(length(PTXQC:::toMzQCList("MS:1000016", "run01", 60)[[1]]$unit), 0)
  expect_equal(PTXQC:::toMzQCList("MS:1000016", "run01", 60, unit = "UO:0000010")[[1]]$unit$name, "second")
  ## suppress the unit
  expect_equal(length(PTXQC:::toMzQCList("MS:4000060", "run01", 100, unit = NA)[[1]]$unit), 0)
})


test_that("toFileURI", {
  expect_equal(PTXQC:::toFileURI("C:\\data\\AG Lab\\run 80%_1.raw"), "file:///C:/data/AG%20Lab/run%2080%25_1.raw")
  expect_equal(PTXQC:::toFileURI("/home/user/run.raw"), "file:////home/user/run.raw")
  expect_equal(PTXQC:::toFileURI("file:///C:/x/run.raw"), "file:///C:/x/run.raw")
  expect_equal(PTXQC:::toFileURI("???/run.raw"), "file:///%3F%3F%3F/run.raw") ## placeholder if mqpar.xml is missing
  
  # use a 'location' that is a valid URI (escaped spaces and no bare '%'), and then validate the resulting mzQC file
  input_file = rmzqc::MzQCinputFile$new(name = "run 80%_1.raw",
                                        ## the mzQC schema requires 'location' to have format 'uri', which does not allow spaces or a bare '%'
                                        location = PTXQC:::toFileURI("C:\\data\\AG Lab\\run 80%_1.raw"),
                                        fileFormat = rmzqc::getCVTemplate("MS:1000563"))
  m = rmzqc::MzQCmzQC$new(version = "1.0.0", creationDate = rmzqc::MzQCDateTime$new(),
                          contactName = "x", contactAddress = "x", description = "x",
                          runQualities = list(rmzqc::MzQCrunQuality$new(
                            rmzqc::MzQCmetadata$new(label = "run", inputFiles = list(input_file),
                                                    analysisSoftware = list(rmzqc::toAnalysisSoftware(id = "MS:1003162", version = "1.0"))),
                            list(rmzqc::toQCMetric(id = "MS:4000059", value = 1)))),
                          controlledVocabularies = list(rmzqc::getCVInfo()))
  f = tempfile(fileext = ".mzQC")
  rmzqc::writeMZQC(f, m)
  expect_true(rmzqc::validateFromFile(f))
  unlink(f)
})


test_that("assembleMZQC", {
  ## a metric with run qualities (two CV terms for the same Raw file) and one setQuality
  m1 = qcMetric$new(helpText = "", workerFcn = function(.self, data) {
    mzqc = c(PTXQC:::toMzQCList("MS:4000060", c("run01", "run02"), c(1000, 2000)),
             PTXQC:::toMzQCList("MS:4000059", "run01", 300),
             PTXQC:::toMzQCList("MS:4000090", "run01;run02",
                                list(list("MS:4000086" = c("my_run_01.raw", "my_run_02.raw"),
                                          "MS:4000081" = c(-1, 1)))))
    return(list(plots = list(), mzQC = mzqc))
  }, qcCat = "", qcName = "test", orderNr = 1)
  m1$setData(data.frame(a = 1))
  ## a second metric, contributing to the same setQuality
  m2 = qcMetric$new(helpText = "", workerFcn = function(.self, data) {
    return(list(plots = list(), mzQC = PTXQC:::toMzQCList("MS:4000091", "run01;run02",
                                                          list(list("MS:4000086" = c("my_run_01.raw", "my_run_02.raw"),
                                                                    "MS:4000081" = c(-2, 2))))))
  }, qcCat = "", qcName = "test2", orderNr = 2)
  m2$setData(data.frame(a = 1))

  mzqc = assembleMZQC(list(m1, m2), raw_file_mapping)
  expect_equal(length(mzqc$runQualities), 2)
  expect_equal(sapply(mzqc$runQualities[[1]]$qualityMetrics, function(m) m$accession), c("MS:4000060", "MS:4000059"))
  expect_equal(sapply(mzqc$runQualities[[2]]$qualityMetrics, function(m) m$accession), "MS:4000060")
  expect_equal(mzqc$runQualities[[1]]$metadata$label, "my_run_01")

  expect_equal(length(mzqc$setQualities), 1)
  sq = mzqc$setQualities[[1]]
  expect_equal(sq$metadata$label, "my_run_01;my_run_02")
  expect_equal(sapply(sq$metadata$inputFiles, function(f) f$name), c("my_run_01.raw", "my_run_02.raw"))
  expect_equal(sapply(sq$qualityMetrics, function(m) m$accession), c("MS:4000090", "MS:4000091"))

  ## PSI-MS CV and Unit Ontology are declared
  expect_equal(sapply(mzqc$controlledVocabularies, function(cv) cv$name),
               c("Proteomics Standards Initiative Mass Spectrometry Ontology", "Unit Ontology"))

  ## valid according to the mzQC schema
  f = tempfile(fileext = ".mzQC")
  rmzqc::writeMZQC(f, mzqc)
  expect_true(rmzqc::validateFromFile(f))
  ## can be read back by rmzqc, including units
  expect_silent(mzqc_in <- rmzqc::readMZQC(f))
  expect_equal(mzqc_in$runQualities[[1]]$qualityMetrics[[1]]$unit[[1]]$accession, "UO:0000189")
  unlink(f)
})


test_that("mapPGColumnsToRawFiles", {
  d_smy = data.frame(experiment = c("e1", "Exp 2", "frac", "frac"), fc.raw.file = c("f1", "f2", "f3", "f4"))
  r = PTXQC:::mapPGColumnsToRawFiles(c("intensity.e1", "lfq.intensity.exp.2", "intensity.frac", "intensity.l.e1", "id"), d_smy)
  expect_equal(r, c(intensity.e1 = "f1", lfq.intensity.exp.2 = "f2", intensity.frac = NA, intensity.l.e1 = NA, id = NA))
  ## no experimental design
  expect_true(all(is.na(PTXQC:::mapPGColumnsToRawFiles(c("intensity.e1"), data.frame(fc.raw.file = "f1")))))
  expect_true(all(is.na(PTXQC:::mapPGColumnsToRawFiles(c("intensity.e1"), NULL))))
})


test_that("mzQC of qcMetric_PG_PCA", {
  ## label-free data, where each experiment is one Raw file
  set.seed(42)
  df_pg = data.frame(intensity.e1 = runif(50), intensity.e2 = runif(50), intensity.e3 = runif(50), contaminant = FALSE)
  raw_file_mapping3 = data.frame(from = c("my_run_01", "my_run_02", "my_run_03"), to = c("run01", "run02", "run03"))
  MAP_pg_groups = data.frame(long = c("intensity.e1", "intensity.e2", "intensity.e3"), short = c("e1", "e2", "e3"))
  MAP_pg_raw = c(intensity.e1 = "run01", intensity.e2 = "run02", intensity.e3 = "run03")
  meta_singleton$data = NULL ## use placeholders for full filenames

  m = PTXQC:::qcMetric_PG_PCA$new()
  suppressWarnings(m$setData(df_pg, list(raw.intensity = MAP_pg_groups$long), MAP_pg_groups,
                             raw_file_mapping = raw_file_mapping3, MAP_pg_raw = MAP_pg_raw))
  expect_equal(names(m$mzQC), "run01;run02;run03")
  pca = m$mzQC[[1]]
  expect_equal(pca$accession, "MS:4000090")
  expect_equal(names(pca$value), c("MS:4000086", "MS:4000081", "MS:4000082")) ## 3 Raw files: at most 2 informative PCs
  expect_equal(as.character(pca$value[["MS:4000086"]]), c("my_run_01.raw", "my_run_02.raw", "my_run_03.raw"))
  expect_equal(as.numeric(pca$value[["MS:4000081"]]), unname(stats::prcomp(t(df_pg[, 1:3]), scale. = TRUE)$x[, 1]))

  ## SILAC channels (two columns per Raw file) cannot be exported
  m = PTXQC:::qcMetric_PG_PCA$new()
  suppressWarnings(m$setData(df_pg, list(raw.intensity = MAP_pg_groups$long), MAP_pg_groups,
                             raw_file_mapping = raw_file_mapping3, MAP_pg_raw = c(intensity.e1 = "run01", intensity.e2 = "run01", intensity.e3 = NA)))
  expect_equal(length(m$mzQC), 0)
  expect_equal(length(m$plots), 1) ## the plot is still there
})


test_that("mzQC of qcMetric_MSMS_MSMSDecal", {
  ## high-res fragment spectra (in ppm), plus low-res (in Da) which are ignored for mzQC
  df_msms = data.frame(fc.raw.file = factor(c("run01", "run01", "run01", "run02")),
                       fragmentation = "HCD",
                       mass.analyzer = c("FTMS", "FTMS", "ITMS", "ITMS"),
                       reverse = c(FALSE, FALSE, FALSE, FALSE),
                       mass.deviations..da. = c("0.001;0.002", "-0.001", "0.3;0.4", "0.3;-0.2"),
                       mass.deviations..ppm. = c("1;2", "-1", "300;400", "300;-200"))
  m = PTXQC:::qcMetric_MSMS_MSMSDecal$new()
  m$setData(df_msms, c("run01", "run02"))
  expect_equal(names(m$mzQC), c("run01", "run01", "run01"))
  expect_equal(unname(sapply(m$mzQC, function(x) x$accession)), c("MS:4000026", "MS:4000027", "MS:4000028"))
  expect_equal(unname(sapply(m$mzQC, function(x) x$value)), c(1, mean(c(1, 2, -1)), sd(c(1, 2, -1))))
})

test_that("mzQC of qcMetric_EVD_IDoverRT", {
  ## MBR transfers are ignored (as for MS:4000103)
  df_evd = data.frame(fc.raw.file = "run01",
                      retention.time = c(1:9, 100), ## in minutes
                      is.transferred = c(rep(FALSE, 9), TRUE))
  m = PTXQC:::qcMetric_EVD_IDoverRT$new()
  m$setData(df_evd)
  expect_equal(unname(sapply(m$mzQC, function(x) x$accession)), c("MS:4000153", "MS:4000154"))
  expect_equal(m$mzQC[[1]]$value, (7 - 3) * 60) ## Q1 = 3 min, Q3 = 7 min
  expect_equal(m$mzQC[[2]]$value, 5 / ((7 - 3) * 60)) ## 5 IDs within [Q1, Q3]
})

## reset the singleton (do not interfere with other tests)
meta_singleton$data = NULL
