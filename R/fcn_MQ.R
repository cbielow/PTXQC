###
### Author: Chris Bielow
###
###

#' Boxplots - one for each condition (=column) in a data frame.
#'
#' Given a data.frame with two/three columns in long format (name, value, [contaminant]; in that order), each group (given from 1st column)
#' is plotted as a bar.
#' Contaminants (if given) are separated and plotted as yellow bars.
#'
#' Boxes are shaded: many NA or Inf lead to more transparency. Allows to easily spot sparse groups
#'
#'
#' @param data    Data frame in long format with numerical expression data
#' @param log2    Apply log2 to the data (yes/no)
#' @param ylab    Label on Y-axis
#' @param mainlab Main title
#' @param sublab  Sub title
#' @param boxes_per_page  Maximum number of boxplots per plot. Yields multiple plots if more groups are given.
#' @param abline          Draw a horizontal green line at the specified y-position (e.g. to indicate target median values)
#' @param coord_flip      Exchange Y and X-axis for better readability
#' @param names           An optional data.frame(long=.., short=..), giving a renaming scheme (long->short) for the 'name' column
#' @return List of ggplot objects
#'
#' @import ggplot2
#' @export
#'
boxplotCompare = function(data,
                          log2 = TRUE,
                          ylab = "intensity",
                          mainlab = ylab,
                          sublab = "",
                          boxes_per_page = 30,
                          abline = NA,
                          coord_flip = TRUE,
                          names = NA)
{

  if (ncol(data) == 2) {
    data$contaminant = FALSE ## add a third column, if missing
  }
  colnames(data) = c("group", "value", "contaminant")

  if (log2) {
    data$value = log2(data$value)
  }

  ## shorten group names
  if (inherits(names, 'data.frame'))
  {
    stopifnot(sort(colnames(names)) == c("long", "short"))
    data$group = names$short[match(data$group, names$long)]
    if (any(is.na(data$group)))
    {
      print(names)
      stop("Group renaming is incomplete! Aborting...")
    }
  }
  ## make it a factor
  if (!inherits(data$group, "factor")) data$group = factor(data$group)

  ## actual number of entries in each column (e.g. LFQ often has 0)
  ncol.stat = plyr::ddply(data, "group", function(x)
    {
      notNA = sum(!is.infinite(x$value) & !is.na(x$value));
      data.frame(n = nrow(x), notNA = notNA, newname = paste0(x$group[1], " (n=", notNA, ")"))
    })
  head(ncol.stat)
  ## rename (augment with '#n')
  data$group2 = ncol.stat$newname[match(data$group, ncol.stat$group)]

  ## check (ddply makes  ncol.stat$newname a factor with matching levels)
  #stopifnot(inherits(data$group2, "factor"))
  #stopifnot(all(as.numeric(data$group) == as.numeric(data$group2))) ## as.numeric() is meaningless on factors with different levels
  data$group = data$group2
  ## remove -inf and NA's
  data = data[!is.infinite(data$value) & !is.na(data$value), ]

  if (nrow(data)== 0){
    return(list(ggText(mainlab,
                   "No intensity found",
                   "red")))
  }
  groups = unique(data$group);
  ## add color for H vs L (if SILAC)
  cols = c("sample" = "black",
           "sample (light)" = "black",
           "sample (medium)" = "blue",
           "sample (heavy)" = "green",
           "contaminant" = "yellow")
  dark_cols = darken(cols)
  names(dark_cols) = names(cols)
  ## assign categories to channels
  cat_names = names(cols)
  cat = factor(cat_names, levels=cat_names)
  data$cat = cat[1]
  if (sum(grepl("^[^HLM]", groups )) == 0 || sum(grepl("^intensity\\.[hlm]\\.", groups )) > 0)
  { ## all start with either L, M or H
    data$cat = cat[2]
    data$cat[grepl("^M", data$group) | grepl("^intensity\\.m\\.", data$group)] = cat[3]
    data$cat[grepl("^H", data$group) | grepl("^intensity\\.h\\.", data$group)] = cat[4]
  }
  data$cat[data$contaminant] = cat[5]

  levels(data$cat)
  ## get rid of unused levels
  data$cat = data$cat[, drop = TRUE]

  ## subset the factor as well (otherwise ggplot will show unused factors in the legend)
  cols_sub = cols[names(cols) %in% levels(data$cat)]
  dark_cols_sub = dark_cols[names(dark_cols) %in% levels(data$cat)]

  ## compute global y-limits (so we can fix it across plots)
  ylims = grDevices::boxplot.stats(data$value)$stats[c(1, 5)]
  ## make sure to include abline (if existing)
  if (!is.na(abline))
  {
    ylims = c(ylims[1], max(ylims[2], abline))
  }

  fcn_boxplot_internal = function(data, abline = NA)
  {
    pl = ggplot(data=data, aes(x = .data$group, y = .data$value, fill = .data$cat, col = .data$cat)) +
      geom_boxplot(varwidth = TRUE) +
      xlab("") +
      ylab(ylab)
    if (coord_flip) {
      pl = pl + coord_flip(ylim = ylims)
    } else {
      pl = pl + coord_cartesian(ylim = ylims)
    }
    pl = pl +
      scale_alpha(guide = "none") +
      scale_fill_manual(values = cols_sub, name = "Category", drop = TRUE) +
      scale_color_manual(values = dark_cols_sub, name = "Category", drop = TRUE) +
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5)) +
      theme(legend.position = ifelse(length(cols_sub)==1, "none", "right")) +
      ggtitle(mainlab, sublab) +
      scale_x_discrete_reverse(factor(unique(data$group)))

    if (!is.na(abline))
    {
      pl = pl + geom_abline(alpha = 0.5, intercept = abline, slope = 0, colour = "green")
    }
    #print(pl)
    return(pl)
  }
  lpl = byXflex(data = data, indices = data$group, subset_size = boxes_per_page, sort_indices = TRUE, FUN = fcn_boxplot_internal, abline)
  return (lpl)
}


#'
#' Extract fragment mass deviation errors from a data.frame from msms.txt
#'
#' Given a data.frame as obtainable from a msms.txt with
#'  - a 'mass.analyzer' column which contains only a single value for the whole column
#'  - a 'mass.deviations..da.' and (if available) 'mass.deviations..ppm.'
#'  - a 'masses' column (only required if 'mass.deviations..ppm.' is unavailable and the mass.analyzer
#'    indicates hig-res data)
#'
#' Mass deviations are extracted from the columns, e.g. each cell containing values separated by
#' semicolons is split into single values. The appropriate unit is chosen (Da or ppm, depending on
#' ITMS or FTMS data). Also the fragmentation type can be used: CID indicates ITMS, HCD to FTMS.
#' This is not 100% safe, but older MQ versions do not report the mass analyzer properly.
#'
#' Sometimes, peptides are identified purely based on MS1, i.e. have no fragments. These will be ignored.
#'
#' If ppm mass deviations are not available, errors in Da will be converted to ppm using the corresponding mass values.
#'
#' @param x Data frame in long format with numerical expression data
#' @param recurse Internal usage only. Leave at 0 when calling.
#' @return  Data frame with mass errors ('msErr') and their 'unit' (Da or ppm) or NULL (if no fragments were given)
#'
#' @export
#'
getFragmentErrors = function(x, recurse = 0)
{
  ## require only one mass analyzer type:
  stopifnot(length(unique(x$mass.analyzer))==1)
  stopifnot(all(c("mass.analyzer", "mass.deviations..da.") %in% colnames(x)))

  convert_Da2PPM = FALSE
  ## note: the "^" is important to avoid matching to " ITMS" -- see fallback below
  if (grepl("^ITMS|^TOF|^CID", x$mass.analyzer[1]) & ("mass.deviations..da." %in% colnames(x)))
  {
    ms2_unit = "[Da]"; ms2_col = "mass.deviations..da."
  } else if (grepl("^FTMS|^HCD|^HCID", x$mass.analyzer[1]) & ("mass.deviations..ppm." %in% colnames(x))) {
    ms2_unit = "[ppm]"; ms2_col = "mass.deviations..ppm."
  } else if (grepl("^FTMS|^HCD|^HCID", x$mass.analyzer[1]) & ("mass.deviations..da." %in% colnames(x))) {
    ## we know its high resolution, but this MQ version only gave us Dalton mass deviations
    ## --> convert back to ppm
    ms2_unit = "[ppm]"; ms2_col = "mass.deviations..da."
    convert_Da2PPM = TRUE
  } else {
    ## fallback if mass.analyzer is 'Unknown' (e.g. for mzXML input)
    if ("mass.deviations..ppm." %in% colnames(x)) {
      ms2_unit = "[ppm]"; ms2_col = "mass.deviations..ppm."
    } else {
      ms2_unit = "[Da]"; ms2_col = "mass.deviations..da."
    }
  }

  ## sometimes, peptides are identified purely based on MS1, i.e. have no fragments
  ## if only those peptides are present here in 'x', then 'err' below will be empty
  ## and no data.frame can be constructed, so...
  if (all(is.na(x[, ms2_col])) || all(nchar(x[, ms2_col]) == 0)) return(NULL)

  err = as.numeric(unlist(strsplit(x[, ms2_col], split=";", fixed = TRUE)))

  ## sometimes, ALL entries are NaN...
  if (all(is.na(err)))  return(NULL)

  if (convert_Da2PPM) {
    stopifnot("masses" %in% colnames(x))
    mass = unlist(strsplit(x$masses, split=";", fixed = TRUE))
    err = err / as.numeric(mass) * 1e6
  }

  abs_error95 = quantile(abs(err), probs = 0.95)
  ## if dimension (Da vs ppm) seem weird, try switching to the other -- but avoid infinite recursion
  if (recurse == 0 & (ms2_unit == "[ppm]") & (abs_error95 > 200)) {
    message(paste0("MS/MS fragment error seems rather large ", abs_error95, ". Reporting in [Da]...\n"))
    x$mass.analyzer = "ITMS"
    return (getFragmentErrors(x, recurse = 1))
  } else if (recurse == 0 & (ms2_unit == "[Da]") & (abs_error95 < 0.2)) {
    message(paste0("MS/MS fragment error seems rather small ", abs_error95, ". Reporting in [ppm]...\n"))
    x$mass.analyzer = paste0(" ", x$mass.analyzer); ## just something which the regex above does not recognize and fallback to ppm
    return (getFragmentErrors(x, recurse = 1))
  }
  return(data.frame(msErr = err, unit = ms2_unit))
}

#'
#' For each missing mass, find the nearest sum of label masses.
#'
#' A PSM can carry several labels (e.g. at the N-terminus and at each lysine), so the mass missing from its theoretical m/z
#' is a sum of label masses. For isotope labels (e.g. SILAC), the summands can differ (e.g. Lys8 and Arg10).
#'
#' @param D Numeric vector of missing masses (in Da), one value per PSM (NA allowed)
#' @param L Numeric vector of label masses (in Da), at least one
#' @param max_labels Single integer: maximal number of labels per PSM
#' @param tol Single number: maximal deviation (in Da) of a missing mass from the nearest sum
#' @return Numeric vector of the same length as 'D': the nearest sum of 1 to 'max_labels' label masses (repetitions allowed),
#'         or NA if 'D' is NA or no sum is within 'tol'
#'
#' @examples
#'   PTXQC:::nearestLabelSum(c(8.015, 18.02, 3), L = c(Lys8 = 8.014199, Arg10 = 10.008269),
#'                           max_labels = 4, tol = 0.05)
#'   ## 8.014199 18.022468 NA
#'
nearestLabelSum = function(D, L, max_labels, tol)
{
  ## all sums of 1 to 'max_labels' labels
  sums = 0
  g = numeric(0)
  for (i in seq_len(max_labels))
  {
    sums = unique(round(as.vector(outer(sums, L, "+")), 6))
    g = c(g, sums)
  }
  g = sort(unique(g))
  if (length(g) == 1) s = rep(g, length(D)) else
  {
    i = findInterval(D, g, all.inside = TRUE) ## D lies between g[i] and g[i + 1] (or beyond the ends)
    s = ifelse(abs(D - g[i]) <= abs(D - g[i + 1]), g[i], g[i + 1])
  }
  s[is.na(D) | abs(D - s) >= tol] = NA
  return(s)
}

#'
#' Determine the label masses which MaxQuant omitted from the theoretical m/z of PSMs.
#'
#' The mass missing from each affected PSM is a sum of label masses (one label per labeled site, e.g. N-terminus and lysines),
#' see \code{nearestLabelSum()}. A set of label masses 'explains' a PSM, if the PSM's missing mass is within 'tol' of such a sum.
#' Known labels are tested first, since their exact masses are known: the repaired mass errors are then exactly the measured mass errors.
#'
#' \enumerate{
#'   \item Isobaric labels (iTRAQ, TMT, TMTpro, iodoTMT), which have the same mass at all labeled sites.
#'         If several explain enough PSMs (e.g. iTRAQ8plex and TMTpro, which differ by only 0.0018 Da), the label with the
#'         smallest median deviation is used.
#'   \item Isotope labels (SILAC: Lys4, Lys6/Arg6, Lys8, Arg10; dimethyl: 0, 4, 8), whose mass depends on the site and the channel,
#'         i.e. a PSM can be missing e.g. Lys8 + Arg10.
#'         Since their masses are almost integer, sums of different labels can be close (e.g. 2 x Lys4 = 8.050 Da vs. Lys8 = 8.014 Da),
#'         i.e. within 'tol'. Thus, the labels are not selected by how many PSMs they explain within 'tol', but each label
#'         is selected if it explains at least 1\% of PSMs on its own (as 1 to 4 labels) within 0.01 Da.
#'         The selected labels must then explain enough PSMs together.
#'   \item If no known label fits (e.g. a custom label, such as a cysteine probe), a single label mass is estimated from the data:
#'         the most frequent missing mass (which may comprise several labels) is divided by 1 to 4, and the largest of these
#'         candidates which explains enough PSMs (with at most 4 labels per PSM) is refined as the median missing mass per label of
#'         the PSMs it explains.
#'         The limit of 4 labels prevents that a small fraction of unknown isotope labels (which are almost integer, e.g. 2.004 Da
#'         for Lys8 and Arg10) is taken as label mass.
#'         This estimate is less accurate than a known label mass: since it is derived from the observed masses, it absorbs the average
#'         mass error of the affected PSMs (i.e. their repaired mass errors are centered at zero, even if the instrument was not).
#'         However, this is better than discarding these PSMs.
#' }
#'
#' @param D Numeric vector of the mass (in Da) missing from the theoretical peptide mass of each affected PSM (one value per PSM; NA/NaN are ignored)
#' @param tol Single number: maximal deviation (in Da) of a PSM's missing mass from a sum of label masses
#' @param min_explained Single number in [0, 1]: minimal fraction of PSMs which must be explained by the label masses
#' @param max_labels Single integer: maximal number of labels per PSM (for known labels)
#' @return Named numeric vector of the label masses (in Da) per labeled site, named by label (or 'estimated');
#'         empty if no label masses explain enough PSMs
#'
#' @examples
#'   L = 229.162932 ## TMT6plex
#'   ## TMT: 229.162932
#'   PTXQC:::getMissingLabelMasses(c(1, 2, 2, 3) * L + c(0.001, -0.002, 0.0005, 0.001))
#'   ## Lys8: 8.014199, Arg10: 10.008269
#'   PTXQC:::getMissingLabelMasses(c(8.0145, 10.0081, 18.0228, 8.0139))
#'
getMissingLabelMasses = function(D, tol = 0.05, min_explained = 0.9, max_labels = 6)
{
  D = D[is.finite(D)]
  if (length(D) == 0) return(numeric(0))
  fractionExplained = function(L, max_n = max_labels) mean(!is.na(nearestLabelSum(D, L, max_n, tol)))

  ## 1) isobaric labels: monoisotopic mass per labeled site
  isobaric = c(iTRAQ4plex = 144.102063, iTRAQ8plex = 304.205360, TMTzero = 224.152478, TMTduplex = 225.155833,
               TMT = 229.162932, TMTpro_zero = 295.189592, TMTpro = 304.207146,
               iodoTMTzero = 324.216141, iodoTMT6plex = 329.226595) ## iodoTMT: on cysteines
  fits = isobaric[sapply(isobaric, fractionExplained) >= min_explained]
  if (length(fits) > 0)
  { ## iTRAQ8plex and TMTpro differ by only 0.0018 Da: pick the label with the smallest deviations
    dev = sapply(fits, function(L) median(abs(D - nearestLabelSum(D, L, max_labels, tol)), na.rm = TRUE))
    return(fits[which.min(dev)])
  }

  ## 2) isotope labels: mass per labeled site and channel
  isotope = c(Lys4 = 4.025107, `Lys6/Arg6` = 6.020129, Lys8 = 8.014199, Arg10 = 10.008269,
              Dimethyl0 = 28.031300, Dimethyl4 = 32.056407, Dimethyl8 = 36.075670)
  votes = sapply(isotope, function(L) { n = round(D / L); mean(n >= 1 & n <= 4 & abs(D - n * L) < 0.01) })
  sel = isotope[votes >= 0.01]
  if (length(sel) > 0 && fractionExplained(sel) >= min_explained) return(sel)

  ## 3) unknown label: use the most frequent missing mass (which may comprise several labels) ...
  t = table(round(D))
  M = as.numeric(names(t)[which.max(t)])
  if (M <= 0) return(numeric(0))
  M = median(D[abs(D - M) <= 0.5])
  ## ... and the largest fraction of it, which explains most PSMs
  for (j in 1:4)
  {
    s = nearestLabelSum(D, M / j, max_labels = 4, tol = tol)
    ok = !is.na(s)
    if (mean(ok) >= min_explained) return(c(estimated = median(D[ok] / round(D[ok] / (M / j)))))
  }
  return(numeric(0))
}

#'
#' Repair the mass errors of PSMs, for which MaxQuant omitted the label masses from the theoretical m/z.
#'
#' MaxQuant sometimes omits the mass of labels (e.g. TMT, iTRAQ or SILAC) from the theoretical m/z (column 'm.z'),
#' while the observed m/z includes them. This results in mass errors of about 1e3 to 1e5 ppm.
#' The observed m/z cannot be recovered precisely from these mass errors, since MaxQuant reports them with
#' only five significant digits (i.e. about +-4 ppm uncertainty at 1e5 ppm). Instead, we use the (calibrated) m/z of the most intense
#' isotope peak (column 'Max intensity m/z 0' of evidence.txt, i.e. 'max.intensity.m.z.0'), shifted to the monoisotopic peak,
#' and add the nearest sum of label masses (see \code{getMissingLabelMasses()} and \code{nearestLabelSum()}) to the theoretical m/z.
#' The uncalibrated mass error is the repaired calibrated mass error plus MaxQuant's calibration shift ('uncalibrated...calibrated.m.z..ppm.').
#'
#' 'Max intensity m/z 0' is not available in all MaxQuant versions: it was found in MaxQuant 1.3 to 2.8.1, but not in 1.0 and 1.2.
#' Within a file, MaxQuant only reports it for PSMs with an MS1 isotope pattern (types 'MULTI-...'), i.e. not for types 'MSMS' and 'ISO-MSMS'.
#' The same holds for the uncalibrated mass error, and all PSMs affected by the bug which we observed were of type 'MULTI-...'.
#' PSMs without 'Max intensity m/z 0' cannot be repaired.
#'
#' @param x Data.frame of the affected PSMs from evidence.txt (one row per PSM), with numeric columns 'm.z', 'charge', 'mass.error..ppm.',
#'          'max.intensity.m.z.0' and 'uncalibrated...calibrated.m.z..ppm.' (if a column is missing, the PSMs cannot be repaired)
#' @param tol Single number: maximal deviation (in Da) of a PSM's missing mass from a sum of label masses
#' @return List with elements 'cal' and 'uncal' (numeric vectors with one value per row of 'x': the repaired calibrated and uncalibrated
#'         mass errors in ppm, or NA if a PSM cannot be repaired), and 'label_masses' (named numeric vector of the label masses in Da,
#'         see \code{getMissingLabelMasses()}; empty if unknown)
#'
repairMassErrors = function(x, tol = 0.05)
{
  res = list(cal = rep(NA_real_, nrow(x)), uncal = rep(NA_real_, nrow(x)), label_masses = numeric(0))
  if (!all(c("m.z", "charge", "mass.error..ppm.", "max.intensity.m.z.0") %in% colnames(x))) return(res)
  iso = 1.00286864 ## average mass difference of a peptide's isotope peaks
  ## observed m/z according to MaxQuant's imprecise mass error: only used to find the isotope peak of 'max.intensity.m.z.0'
  obs_imprecise = x$m.z * (1 + x$mass.error..ppm. / 1e6)
  k = round((x$max.intensity.m.z.0 - obs_imprecise) * x$charge / iso) ## 0 = monoisotopic peak
  obs = x$max.intensity.m.z.0 - k * iso / x$charge
  D = (obs - x$m.z) * x$charge ## mass missing from the theoretical m/z
  D[!(k %in% 0:5)] = NA
  res$label_masses = getMissingLabelMasses(D, tol = tol)
  if (length(res$label_masses) == 0) return(res)
  S = nearestLabelSum(D, res$label_masses, max_labels = 6, tol = tol) ## NA if the PSM is not explained
  theo = x$m.z + S / x$charge
  res$cal = (obs - theo) / theo * 1e6
  if ("uncalibrated...calibrated.m.z..ppm." %in% colnames(x)) res$uncal = res$cal + x$uncalibrated...calibrated.m.z..ppm.
  return(res)
}

#'
#' Detect (and fix) wrong mass errors reported by MaxQuant, and detect Raw files which are out of calibration.
#'
#' MaxQuant sometimes omits label masses (e.g. TMT, iTRAQ or SILAC) from the theoretical m/z of PSMs, and reports mass errors of
#' about 1e3 to 1e5 ppm. A PSM is considered affected if its (calibrated or uncalibrated) mass error is larger than 1000 ppm, or corresponds
#' to more than 3 Da (since small labels, e.g. SILAC Lys4 with 4.025 Da, give less than 1000 ppm on peptides larger than 4025 Da).
#' Affected PSMs are repaired (see \code{repairMassErrors()}), or set to NA if that fails.
#'
#' Returns a list of items for both diagnostics and a fixed evidence data.frame.
#' Also two strings with messages are returned, which can serve as user message for
#' pre and post calibration status.
#'
#' @param df_evd Data.frame of evidence.txt (one row per PSM) with columns 'fc.raw.file', 'mass.error..ppm.', 'uncalibrated.mass.error..ppm.',
#'               and (for detecting affected PSMs by their missing mass, and repairing them, see \code{repairMassErrors()})
#'               'm.z', 'charge', 'max.intensity.m.z.0' and 'uncalibrated...calibrated.m.z..ppm.'
#' @param df_idrate Data.frame from summary.txt, giving ID rates for each raw file (cols: "ms.ms.identified....", "fc.raw.file"). Can also be NULL.
#' @param tolerance_sd_PCoutOfCal Maximal standard deviation allowed before considered 'failed'
#' @param low_id_rate Minimum ID rate in Percent before a Raw file is considered 'failed'
#' @return list of data (stats, affected_raw_files (i.e. most mass errors are wrong and could not be repaired), df_evd, recal_message, recal_message_post)
#'
#'
fixCalibration = function(df_evd, df_idrate = NULL, tolerance_sd_PCoutOfCal = 2, low_id_rate = 1)
{

  if (!checkInput(c("fc.raw.file", "mass.error..ppm.", "uncalibrated.mass.error..ppm."), df_evd)) return(NULL)

  ## MaxQuant bug: huge mass errors, since label masses are missing from the theoretical m/z --> repair these PSMs (or set them to NA)
  is_bug = (abs(df_evd$mass.error..ppm.) > 1e3) | (abs(df_evd$uncalibrated.mass.error..ppm.) > 1e3)
  if (all(c("m.z", "charge") %in% colnames(df_evd)))
  { ## small labels (e.g. SILAC Lys4) give less than 1000 ppm on large peptides: use the missing mass (in Da) as well
    mass_1e6 = df_evd$m.z * df_evd$charge / 1e6
    is_bug = is_bug | (abs(df_evd$mass.error..ppm. * mass_1e6) > 3) | (abs(df_evd$uncalibrated.mass.error..ppm. * mass_1e6) > 3)
  }
  is_bug[is.na(is_bug)] = FALSE
  label_masses = numeric(0)
  if (any(is_bug))
  {
    rep = repairMassErrors(df_evd[is_bug, , drop = FALSE])
    label_masses = rep$label_masses
    df_evd$mass.error..ppm.[is_bug] = rep$cal
    df_evd$uncalibrated.mass.error..ppm.[is_bug] = rep$uncal
  }
  is_unfixed = is_bug & !is.finite(df_evd$mass.error..ppm.)

  ## heuristic to determine if the instrument is completely out of calibration,
  ## i.e. all ID's are false positives, since the Precursor mass is wrong
  ## -- we use the SD; if larger than 2ppm,
  ## then ID's are supposedly random
  ## -- alt: we use the 1%-to-99% quantile range: if > 10ppm
  ## -- uninformative for detection is the distribution (it's still Gaussian for a strange reason)
  MS1_decal_smr = plyr::ddply(data.frame(df_evd[, c("fc.raw.file", "mass.error..ppm.", "uncalibrated.mass.error..ppm.")], is_bug, is_unfixed), "fc.raw.file", function(x)
    data.frame(n = nrow(x),
               sd = round(sd(x$mass.error..ppm., na.rm = TRUE), 1),
               sd_uncal = round(sd(x$uncalibrated.mass.error..ppm., na.rm = TRUE), 1),
               range = diff(quantile(x$mass.error..ppm., c(0.01, 0.99), na.rm = TRUE)),
               hasMassErrorBug = any(x$is_bug),
               hasMassErrorBug_unfixable = sum(x$is_unfixed) > nrow(x) / 2) ## the remaining PSMs are not representative
  )
  ## additionally use MS2-ID rate (should be below 1%)
  if (is.null(df_idrate)) {
    MS1_decal_smr$ms.ms.identified.... = 0 ## upon no info: assume low IDrate
  } else {
    MS1_decal_smr = merge(MS1_decal_smr, df_idrate)
  }
  MS1_decal_smr$lowIDRate = MS1_decal_smr$ms.ms.identified.... < low_id_rate

  recal_message = ""
  n_repaired = sum(is_bug & !is_unfixed)
  if (n_repaired > 0) recal_message = sprintf("MQ bug: %d PSMs repaired (missing label mass: %s)", n_repaired,
                                              paste(sprintf("%s %.3f Da", names(label_masses), label_masses), collapse = ", "))
  if (any(is_unfixed)) recal_message = paste0(recal_message, ifelse(n_repaired > 0, "\n", "MQ bug: "), sum(is_unfixed), " PSMs with invalid mass error removed")
  recal_message_post = recal_message

  MS1_decal_smr$outOfCal = (MS1_decal_smr$sd > tolerance_sd_PCoutOfCal) &
    (MS1_decal_smr$lowIDRate) &
    (MS1_decal_smr$sd < 100)  ## upper bound, to distinguish from MQ bug (which has much larger SD's)
  ## NA's are possible if only a single peptide was seen (yielding MS1_decal_smr$sd == NA)
  MS1_decal_smr$outOfCal[is.na(MS1_decal_smr$outOfCal)] = FALSE

  ## report too small search tolerance
  if (any(MS1_decal_smr$outOfCal)) recal_message = paste0("search tolerance too small (since sd > ", tolerance_sd_PCoutOfCal,")", sep="")


  ## Raw files where most mass errors are wrong and could not be repaired
  affected_raw_files = MS1_decal_smr$fc.raw.file[MS1_decal_smr$hasMassErrorBug_unfixable]


  return(list(stats = MS1_decal_smr,
              affected_raw_files = affected_raw_files,
              df_evd = df_evd[, c("mass.error..ppm.", "uncalibrated.mass.error..ppm.", "fc.raw.file")],
              recal_message = recal_message,
              recal_message_post = recal_message_post
              ))
}


#'
#' Map intensity columns of proteinGroups.txt to Raw files.
#'
#' MaxQuant names the intensity columns in proteinGroups.txt by experiment, e.g. 'Intensity exp1' and 'LFQ intensity exp1'
#' (which become 'intensity.exp1' and 'lfq.intensity.exp1' when read by MQDataReader).
#' Using the experimental design from summary.txt (columns 'experiment' and 'fc.raw.file'), each column is linked to the
#' Raw file of this experiment. This only works if the experiment consists of exactly one Raw file, i.e.
#' fractionated experiments or label-specific columns (e.g. SILAC 'intensity.l.exp1') cannot be mapped.
#' MaxQuant 1.4 and earlier do not report the experiment of a Raw file in summary.txt (only a separate row per experiment),
#' thus no column can be mapped for these versions.
#'
#' @param pg_cols Vector of strings: the column names of proteinGroups.txt (as read by MQDataReader, i.e. lower case, with dots instead of spaces)
#' @param d_smy Data.frame of summary.txt (as read by MQDataReader; one row per Raw file), with columns 'experiment' and 'fc.raw.file'. Can be NULL.
#' @return Named vector of strings: the fc.raw.file's (one per entry of 'pg_cols', which are the names). Columns which cannot be mapped to exactly one Raw file are NA.
#'
#' @examples
#'   d_smy = data.frame(experiment = c("e1", "e2", "frac", "frac"),
#'                      fc.raw.file = c("f1", "f2", "f3", "f4"))
#'   pg_cols = c("intensity.e1", "lfq.intensity.e2", "intensity.frac", "intensity.l.e1")
#'   PTXQC:::mapPGColumnsToRawFiles(pg_cols, d_smy)
#'   ## --> c(intensity.e1 = "f1", lfq.intensity.e2 = "f2", intensity.frac = NA, intensity.l.e1 = NA)
#'
mapPGColumnsToRawFiles = function(pg_cols, d_smy)
{
  out = stats::setNames(rep(NA_character_, length(pg_cols)), pg_cols)
  if (is.null(d_smy) || !all(c("experiment", "fc.raw.file") %in% colnames(d_smy))) return(out)

  experiment = as.character(d_smy$experiment)
  ## only experiments with a single Raw file can be mapped
  exp_count = table(experiment)
  idx_single = which(!is.na(experiment) & experiment != "" & experiment %in% names(exp_count)[exp_count == 1])
  if (length(idx_single) == 0) return(out)

  for (prefix in c("Intensity", "LFQ intensity"))
  {
    ## mimic the column name mangling of read.delim() and MQDataReader::readMQ()
    exp_cols = tolower(make.names(paste(prefix, experiment[idx_single])))
    idx = match(pg_cols, exp_cols)
    out[!is.na(idx)] = as.character(d_smy$fc.raw.file[idx_single[idx[!is.na(idx)]]])
  }
  return(out)
}
