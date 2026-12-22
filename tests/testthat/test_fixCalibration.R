context("fixCalibration.R")

## simulate MaxQuant's evidence.txt, where the label mass is missing from the theoretical m/z of TMT-labeled PSMs
simulateEvidence = function(label_mass, n_labels, true_ppm, shift_ppm = 0.5, iso_peak = 0)
{
  p = 1.007276
  mass = seq(800, 2500, length.out = length(n_labels)) ## peptide mass without labels
  charge = rep(c(2, 3), length.out = length(n_labels))
  mz = mass / charge + p                                ## MaxQuant's theoretical m/z (lacking the labels)
  obs = ((mass + n_labels * label_mass) / charge + p) * (1 + true_ppm / 1e6)
  cal = signif((obs - mz) / mz * 1e6, 5)               ## MaxQuant writes 5 significant digits
  data.frame(fc.raw.file = "file A",
             m.z = mz, charge = charge,
             mass.error..ppm. = cal,
             uncalibrated.mass.error..ppm. = cal + shift_ppm,
             uncalibrated...calibrated.m.z..ppm. = shift_ppm,
             max.intensity.m.z.0 = obs + iso_peak * 1.00286864 / charge)
}

test_that("getMissingLabelMass", {
  TMT = 229.162932
  expect_equal(PTXQC:::getMissingLabelMass(c(1, 2, 2, 3) * TMT + c(0.001, -0.002, 0.0005, 0.001)), TMT)
  ## TMTpro and iTRAQ8plex differ by 0.0018 Da
  expect_equal(PTXQC:::getMissingLabelMass(c(1, 2, 2, 1, 1) * 304.207146 + c(0.0003, -0.0002, 0.0001, 0, 0.0002)), 304.207146)
  expect_equal(PTXQC:::getMissingLabelMass(c(1, 2, 2, 1, 1) * 304.205360 + c(0.0003, -0.0002, 0.0001, 0, 0.0002)), 304.205360)
  ## unknown label: estimated from the data (most PSMs carry 2 labels)
  expect_equal(PTXQC:::getMissingLabelMass(c(1, 2, 2, 2, 3) * 324.216), 324.216)
  ## no common label mass
  expect_true(is.na(PTXQC:::getMissingLabelMass(c(-34.07, 28.03, -68.14, 56.06, -28.03))))
  expect_true(is.na(PTXQC:::getMissingLabelMass(numeric(0))))
})

test_that("fixCalibration repairs missing label masses", {
  set.seed(42)
  N = 200
  true_ppm = rnorm(N, mean = 0.3, sd = 0.5)
  d = simulateEvidence(label_mass = 229.162932, n_labels = sample(1:3, N, replace = TRUE), true_ppm = true_ppm, iso_peak = rep(0:1, length.out = N))
  expect_true(all(d$mass.error..ppm. > 1e4))
  fc = PTXQC:::fixCalibration(d)
  expect_equal(fc$df_evd$mass.error..ppm., true_ppm, tolerance = 1e-3, scale = 1)
  expect_equal(fc$df_evd$uncalibrated.mass.error..ppm., true_ppm + 0.5, tolerance = 1e-3, scale = 1)
  expect_equal(fc$stats$sd, round(sd(true_ppm), 1))
  expect_true(fc$stats$hasMassErrorBug)
  expect_false(fc$stats$hasMassErrorBug_unfixable)
  expect_equal(length(fc$affected_raw_files), 0)
  expect_match(fc$recal_message, "200 PSMs repaired \\(missing label mass: 229.163 Da\\)")

  ## unaffected PSMs remain as they are; PSMs which cannot be repaired are removed
  d2 = d
  d2$mass.error..ppm.[1:3] = c(0.1, -0.2, 0.3)
  d2$uncalibrated.mass.error..ppm.[1:3] = c(0.6, 0.3, 0.8)
  d2$max.intensity.m.z.0[4] = d2$max.intensity.m.z.0[4] + 0.2 ## no multiple of the label mass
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
