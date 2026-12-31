context("fixCalibration.R")

## simulate MaxQuant's evidence.txt, where label masses are missing from the theoretical m/z of labeled PSMs
## (missing: numeric vector of the missing mass per PSM)
simulateEvidence = function(missing, true_ppm, mass = seq(800, 2500, length.out = length(missing)), shift_ppm = 0.5, iso_peak = 0)
{
  p = 1.007276
  ## 'mass' is the peptide mass without labels
  charge = rep(c(2, 3), length.out = length(missing))
  mz = mass / charge + p                                ## MaxQuant's theoretical m/z (lacking the labels)
  obs = ((mass + missing) / charge + p) * (1 + true_ppm / 1e6)
  cal = signif((obs - mz) / mz * 1e6, 5)               ## MaxQuant writes 5 significant digits
  data.frame(fc.raw.file = "file A",
             m.z = mz, charge = charge,
             mass.error..ppm. = cal,
             uncalibrated.mass.error..ppm. = cal + shift_ppm,
             uncalibrated...calibrated.m.z..ppm. = shift_ppm,
             max.intensity.m.z.0 = obs + iso_peak * 1.00286864 / charge)
}

test_that("nearestLabelSum", {
  L = c(Lys8 = 8.014199, Arg10 = 10.008269)
  expect_equal(PTXQC:::nearestLabelSum(c(8.015, 18.02, 3, NA), L, max_labels = 4, tol = 0.05), c(8.014199, 18.022468, NA, NA))
  ## at most 'max_labels' labels
  expect_equal(PTXQC:::nearestLabelSum(c(2, 3, 4) * 229.162932, c(TMT = 229.162932), max_labels = 3, tol = 0.05), c(2, 3, NA) * 229.162932)
})

test_that("getMissingLabelMasses", {
  TMT = 229.162932
  expect_equal(PTXQC:::getMissingLabelMasses(c(1, 2, 2, 3) * TMT + c(0.001, -0.002, 0.0005, 0.001)), c(TMT = TMT))
  ## TMTpro and iTRAQ8plex differ by 0.0018 Da
  expect_equal(PTXQC:::getMissingLabelMasses(c(1, 2, 2, 1, 1) * 304.207146 + c(0.0003, -0.0002, 0.0001, 0, 0.0002)), c(TMTpro = 304.207146))
  expect_equal(PTXQC:::getMissingLabelMasses(c(1, 2, 2, 1, 1) * 304.205360 + c(0.0003, -0.0002, 0.0001, 0, 0.0002)), c(iTRAQ8plex = 304.205360))
  ## SILAC: sums of different label masses
  K4 = 4.025107; R6 = 6.020129; K8 = 8.014199; R10 = 10.008269
  expect_equal(PTXQC:::getMissingLabelMasses(c(K8, R10, 2 * K8, K8 + R10, 2 * R10, K8, R10) + 0.002), c(Lys8 = K8, Arg10 = R10))
  ## ... 2 x Lys4 (8.050 Da) is close to Lys8 (8.014 Da): only select Lys8 if PSMs are missing exactly Lys8
  expect_equal(PTXQC:::getMissingLabelMasses(c(K4, R6, 2 * K4, K4 + R6, K4, R6)), c(Lys4 = K4, `Lys6/Arg6` = R6))
  expect_equal(PTXQC:::getMissingLabelMasses(c(K4, R6, K8, R10, 2 * K4, K8, R10)), c(Lys4 = K4, `Lys6/Arg6` = R6, Lys8 = K8, Arg10 = R10))
  ## iodoTMT (on cysteines)
  expect_equal(PTXQC:::getMissingLabelMasses(c(1, 1, 2, 1) * 324.216141 + c(0.001, -0.001, 0.002, 0)), c(iodoTMTzero = 324.216141))
  expect_equal(PTXQC:::getMissingLabelMasses(c(1, 1, 2, 1) * 329.226595 + c(0.001, -0.001, 0.002, 0)), c(iodoTMT6plex = 329.226595))
  ## unknown label: estimated from the data (most PSMs carry 2 labels)
  expect_equal(PTXQC:::getMissingLabelMasses(c(1, 2, 2, 2, 3) * 350.123), c(estimated = 350.123))
  ## unknown isotope labels: do not estimate a fraction of them (here: 2 Da), which needs more than 4 labels per PSM
  expect_equal(PTXQC:::getMissingLabelMasses(c(rep(8, 50), rep(10, 40))), numeric(0))
  ## no common label mass
  expect_equal(PTXQC:::getMissingLabelMasses(c(-34.07, 28.03, -68.14, 56.06, -28.03)), numeric(0))
  expect_equal(PTXQC:::getMissingLabelMasses(numeric(0)), numeric(0))
})

test_that("fixCalibration repairs missing label masses", {
  set.seed(42)
  N = 200
  true_ppm = rnorm(N, mean = 0.3, sd = 0.5)
  d = simulateEvidence(missing = sample(1:3, N, replace = TRUE) * 229.162932, true_ppm = true_ppm, iso_peak = rep(0:1, length.out = N))
  expect_true(all(d$mass.error..ppm. > 1e4))
  fc = PTXQC:::fixCalibration(d)
  expect_equal(fc$df_evd$mass.error..ppm., true_ppm, tolerance = 1e-3, scale = 1)
  expect_equal(fc$df_evd$uncalibrated.mass.error..ppm., true_ppm + 0.5, tolerance = 1e-3, scale = 1)
  expect_equal(fc$stats$sd, round(sd(true_ppm), 1))
  expect_true(fc$stats$hasMassErrorBug)
  expect_false(fc$stats$hasMassErrorBug_unfixable)
  expect_equal(length(fc$affected_raw_files), 0)
  expect_match(fc$recal_message, "200 PSMs repaired \\(missing label mass: TMT 229.163 Da\\)")

  ## unaffected PSMs remain as they are; PSMs which cannot be repaired are removed
  d2 = d
  d2$mass.error..ppm.[1:3] = c(0.1, -0.2, 0.3)
  d2$uncalibrated.mass.error..ppm.[1:3] = c(0.6, 0.3, 0.8)
  d2$max.intensity.m.z.0[4] = d2$max.intensity.m.z.0[4] + 0.2 ## no sum of label masses
  fc2 = PTXQC:::fixCalibration(d2)
  expect_equal(fc2$df_evd$mass.error..ppm.[1:3], c(0.1, -0.2, 0.3))
  expect_true(is.na(fc2$df_evd$mass.error..ppm.[4]))
  expect_true(is.na(fc2$df_evd$uncalibrated.mass.error..ppm.[4]))
  expect_match(fc2$recal_message, "196 PSMs repaired.*\n1 PSMs with invalid mass error removed")

  ## without the observed m/z, the PSMs cannot be repaired
  fc3 = PTXQC:::fixCalibration(d[, colnames(d) != "max.intensity.m.z.0"])
  expect_true(all(is.na(fc3$df_evd$mass.error..ppm.)))
  expect_true(fc3$stats$hasMassErrorBug_unfixable)
  expect_equal(fc3$affected_raw_files, "file A")

  ## no bug: nothing changes
  d4 = data.frame(fc.raw.file = "file A", mass.error..ppm. = true_ppm, uncalibrated.mass.error..ppm. = true_ppm + 0.5)
  fc4 = PTXQC:::fixCalibration(d4)
  expect_equal(fc4$df_evd$mass.error..ppm., true_ppm)
  expect_false(fc4$stats$hasMassErrorBug)
  expect_equal(fc4$recal_message, "")
})

test_that("fixCalibration repairs missing SILAC label masses", {
  set.seed(42)
  N = 200
  true_ppm = rnorm(N, mean = -0.2, sd = 0.8)
  K4 = 4.025107; R6 = 6.020129; K8 = 8.014199; R10 = 10.008269
  missing = sample(c(K4, R6, K8, R10, 2 * K4, K4 + R6, 2 * K8, K8 + R10), N, replace = TRUE)
  mass = seq(800, 2500, length.out = N)
  mass[1:10] = 5000 ## large peptides: less than 1000 ppm mass error (but more than 3 Da)
  missing[1:10] = K4
  d = simulateEvidence(missing = missing, true_ppm = true_ppm, mass = mass)
  expect_true(all(abs(d$mass.error..ppm.[1:10]) < 1e3))
  fc = PTXQC:::fixCalibration(d)
  expect_equal(fc$df_evd$mass.error..ppm., true_ppm, tolerance = 1e-3, scale = 1)
  expect_match(fc$recal_message, "200 PSMs repaired \\(missing label mass: Lys4 4.025 Da, Lys6/Arg6 6.020 Da, Lys8 8.014 Da, Arg10 10.008 Da\\)")
})
