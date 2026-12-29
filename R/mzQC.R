

#' 
#' Define a Singleton class which holds the full raw filenames (+path) and their PSI-MS CV terms for usage in the mzQC metadata
#' 
#' The internal data is filled using, e.g. 'getMetaFilenames()'
#' 
#' @export
#' 
QCMetaFilenames <- R6::R6Class("QCMetaFilenames", inherit = R6P::Singleton, public = list(
  #' @field data Stores the data of the singleton. Set the data once before using the singleton all over the place
  data = NULL
))


#'
#' Parses the given mqpar.xml file (or, if not found, tries the 'txt_folder' + '/../../' folder (i.e. where the raw data should be)) to extract the full filepaths for all Raw files
#' 
#' @param mqpar_file Location of the mqpar.xml (can be empty, if unknown)
#' @param txt_folder Fallback option: path to the txt folder (which contains evidence.txt, etc)
#'
#' @return May return 'NULL' if no mqpar.xml could be found.
#'         Otherwise: data.frame with columns:
#'         \itemize{
#'           \item 'file' (no path), 'path' (full path incl. names)
#'           \item 'file_no_suffix' (as 'file' but without suffix) 
#'           \item 'CV' (CV term for filetype, e.g. for Thermo Raw)
#'         }
#'
getMetaFilenames = function(mqpar_file, txt_folder)
{
  out = NULL
  ## mqpar_file = "Z:\\projects\\QC\\PTXQC\\data\\ecoli_small\\mqpar.xml"
  ## txt_folder = "Z:\\projects\\QC\\PTXQC\\data\\ecoli_small\\combined\\txt\\"
  xml_rawfiles = getMQPARValue(mqpar_file, "//string[parent::filePaths|parent::Filenames]", allow_multiple = TRUE)
  if (is.null(xml_rawfiles)) {
    ## try again using parent directory
    warning("No mqpar.xml found in '", mqpar_file, "'. Trying two folders up.")
    up_dir = paste0(txt_folder, "/../../mqpar.xml")
    xml_rawfiles = getMQPARValue(up_dir, "//string[parent::filePaths|parent::Filenames]", allow_multiple = TRUE)
  }
  ## second try...
  if (is.null(xml_rawfiles)) {
    warning("No mqpar.xml found in '", up_dir, "'. Giving up to read full file paths The mqQC file will contain incomplete information and may not validate.")
  } else {
    ## cannot use 'eval(expr_fn_map)$raw_file_mapping' yet, since we do not have read any .txt files which fills the mapping
    out = data.frame(file = basename(xml_rawfiles), path = xml_rawfiles, file_no_suffix = rmzqc::removeFileSuffix(basename(xml_rawfiles)), CV = rmzqc::filenameToCV(xml_rawfiles))
  }
  return (out)
}


#'
#' Convert a file path to a 'file:///' URI, as required for the 'location' of an mzQC inputFile.
#'
#' Backslashes become slashes, and all characters which are not allowed in a URI (e.g. spaces or '%')
#' are percent-encoded, while '/' and ':' (e.g. of a drive letter) are kept.
#'
#' @param path A single string: a file path (Windows or Unix), optionally already starting with 'file:///'
#' @return A single string: the URI
#'
#' @examples
#'   PTXQC:::toFileURI("C:\\data\\my file 80%.raw")  ## "file:///C:/data/my%20file%2080%25.raw"
#'
toFileURI = function(path)
{
  path = gsub("\\", "/", path, fixed = TRUE)
  path = sub("^file:///", "", path)
  enc = utils::URLencode(path, reserved = TRUE, repeated = TRUE)
  enc = gsub("%2F", "/", enc, fixed = TRUE)
  enc = gsub("%3A", ":", enc, fixed = TRUE)
  return(paste0("file:///", enc))
}


#'
#' Get the mzQC inputFile (and a label) for a Raw file, using the full filenames from the mqpar.xml (if available)
#'
#' @param fc.raw.file A single string: the (possibly shortened) name of the Raw file, as in column 'fc.raw.file' (i.e. the 'to' column of 'raw_file_mapping')
#' @param raw_file_mapping A data.frame with cols 'from', 'to' and maybe 'best.effort' (if shorting was unsuccessful), as e.g. obtained by a FilenameMapper$raw_file_mapping
#' @return A list with elements 'label' (the full Raw file name without path/suffix) and 'inputFile' (an MzQCinputFile object)
#'
#' @import rmzqc
#'
getInputFileTemplate = function(fc.raw.file, raw_file_mapping)
{

  idx = which(raw_file_mapping$to == fc.raw.file)
  if (length(idx) != 1) stop("fc.raw.file '", fc.raw.file, "' is not (or not unique) in mapping table.")
  
  raw_file = as.character(raw_file_mapping$from[idx])
  meta = QCMetaFilenames$new()$data
  if (is.null(meta) || sum(meta$file_no_suffix == raw_file) == 0) {
    ## no mqpar.xml found
    ## we're just guessing here...
    warning("Cannot properly fill metadata of mzQC file, since full filenames are unknown due to missing mqpar.xml. Using placeholders.")
    filename = paste0(raw_file, ".raw"); 
    location = paste0("???/", filename);
    accession = rmzqc::filenameToCV(filename)
  } else {
    idx_meta = which(meta$file_no_suffix == raw_file)
    filename = as.character(meta$file[idx_meta])
    location = as.character(meta$path[idx_meta])
    accession = as.character(meta$CV[idx_meta])
  }
  location = toFileURI(location)
  file_format = rmzqc::getCVTemplate(accession = accession)

  return(list(label = raw_file,
              inputFile = rmzqc::MzQCinputFile$new(filename, location, file_format)))
}

#'
#' Get the mzQC analysisSoftware entry for PTXQC
#'
#' @return An MzQCanalysisSoftware object
#'
getPTXQCSoftware = function()
{
  return(rmzqc::toAnalysisSoftware(id = "MS:1003162", version = as.character(utils::packageVersion("PTXQC"))))
}

#'
#' Get the mzQC controlledVocabulary entry for the Unit Ontology (UO)
#'
#' UO terms are used for units of quality metrics and as columns of table metrics.
#' The URI and version are identical to the examples of the mzQC specification.
#'
#' @return An MzQCcontrolledVocabulary object
#'
getUnitOntologyInfo = function()
{
  return(rmzqc::MzQCcontrolledVocabulary$new(name = "Unit Ontology",
                                             uri = "https://raw.githubusercontent.com/bio-ontology-research-group/unit-ontology/v2023-05-23/unit-ontology.obo",
                                             version = "v2023-05-23"))
}

#'
#' Get an mzQC cvParameter for a unit, e.g. 'UO:0000169' (parts per million)
#'
#' Note: we do not use rmzqc::getCVTemplate(), since UO terms occur twice in its CV dictionary (yielding two names).
#'
#' @param accession A single string: the accession of a unit (usually from the UO, but some are from the PSI-MS CV, e.g. 'MS:1000040' (m/z))
#' @return An MzQCcvParameter object, or NULL if the accession is unknown
#'
getUnitTemplate = function(accession)
{
  cv = rmzqc::getCVSingleton()$getCV()
  name = unique(as.character(cv$name[cv$id == accession]))
  if (length(name) == 0) {
    warning("The unit '", accession, "' is unknown in the current CV. Omitting unit.", immediate. = TRUE)
    return(NULL)
  }
  return(rmzqc::MzQCcvParameter$new(accession = accession, name = name[1]))
}

#'
#' Get an mzQC runQuality without actual metrics, but with full metadata
#'
#' @param fc.raw.file For which run
#' @param raw_file_mapping A data.frame with cols 'from', 'to' and maybe 'best.effort' (if shorting was unsuccessful), as e.g. obtained by a FilenameMapper$raw_file_mapping
#' @return An MzQCrunQuality object
#'
#' @import rmzqc
#'
getRunQualityTemplate = function(fc.raw.file, raw_file_mapping)
{
  input = getInputFileTemplate(fc.raw.file, raw_file_mapping)
  out = rmzqc::MzQCrunQuality$new(rmzqc::MzQCmetadata$new(input$label,
                                                          list(input$inputFile),
                                                          list(getPTXQCSoftware())),
                                  list())
  return(out)
}

#'
#' Get an mzQC setQuality (for a set of runs) without actual metrics, but with full metadata
#'
#' The label of the set is the concatenation of the full Raw file names (separated by ';').
#'
#' @param fc.raw.files Vector of strings: the (possibly shortened) Raw file names of the runs which form the set, as in column 'fc.raw.file'
#'                     (i.e. the 'to' column of 'raw_file_mapping')
#' @param raw_file_mapping A data.frame with cols 'from', 'to' and maybe 'best.effort' (if shorting was unsuccessful), as e.g. obtained by a FilenameMapper$raw_file_mapping
#' @return An MzQCsetQuality object
#'
#' @import rmzqc
#'
getSetQualityTemplate = function(fc.raw.files, raw_file_mapping)
{
  inputs = lapply(fc.raw.files, getInputFileTemplate, raw_file_mapping = raw_file_mapping)
  label = paste(sapply(inputs, function(x) x$label), collapse = ";")
  out = rmzqc::MzQCsetQuality$new(rmzqc::MzQCmetadata$new(label,
                                                          lapply(inputs, function(x) x$inputFile),
                                                          list(getPTXQCSoftware())),
                                  list())
  return(out)
}

#'
#' Create mzQC quality metrics for a single CV term, e.g. one value for each Raw file.
#'
#' Convenience function for the workerFcn() of qcMetrics, which can directly assign the result to its 'mzQC' member
#' (or concatenate the results of multiple calls using c()).
#'
#' Entries whose value is NULL, NA, NaN or infinite are skipped, since they cannot be represented in mzQC.
#' n-tuples and table columns are always written as JSON arrays (even if they have only a single element).
#'
#' The unit of the metric is taken from the CV (relationship 'has_units'), if the CV defines exactly one unit.
#' If the CV lists alternative units (e.g. second or minute), you need to pass the unit explicitly.
#'
#' @param accession A single string: the accession of a QC metric in the PSI-MS CV, e.g. 'MS:4000059'
#' @param qc_names Vector of strings: the name of each entry, i.e. an fc.raw.file (for a runQuality) or a concatenation of fc.raw.files using ';' (for a setQuality)
#' @param values The values, one for each entry in 'qc_names'. Either a vector (for single values),
#'               or a list (for single values, n-tuples, or tables). An n-tuple is a vector of length n.
#'               A table is a named list of equally long vectors (one for each column),
#'               where names are the CV accessions of the columns, e.g. \code{list("MS:1000041" = 1:3, "UO:0000191" = c(0.2, 0.7, 0.1))}.
#' @param unit A single string: the accession of the unit, e.g. 'UO:0000010' (second). Use NULL (default) to take the unit from the CV, or NA for no unit.
#' @return A named list of MzQCqualityMetric objects (names can be duplicated, if 'qc_names' contains duplicates)
#'
#' @examples
#'   ## number of MS2 spectra for two Raw files
#'   PTXQC:::toMzQCList("MS:4000060", c("file A", "file B"), c(15012, 14998))
#'   ## missed cleavages fractions (a table) for one Raw file
#'   PTXQC:::toMzQCList("MS:4000215", "file A",
#'                      list(list("MS:1003044" = 0:2, "UO:0000191" = c(0.8, 0.15, 0.05))))
#'
#' @import rmzqc
#'
toMzQCList = function(accession, qc_names, values, unit = NULL)
{
  if (length(qc_names) != length(values)) stop("toMzQCList(): 'qc_names' and 'values' must have the same length")

  is_valid = function(v) {
    if (is.null(v) || length(v) == 0) return(FALSE)
    if (is.list(v)) return(all(vapply(v, is_valid, logical(1))))
    if (is.numeric(v)) return(all(is.finite(v)))
    return(!any(is.na(v)))
  }

  ## the CV might be outdated (e.g. if rmzqc could not download the latest version and uses its internal copy)
  cv_entry = suppressWarnings(rmzqc::getCVSingleton()$byID(accession))
  if (is.null(cv_entry)) {
    warning("The CV term '", accession, "' is unknown in the current PSI-MS CV (possibly outdated). Skipping its export to mzQC.", immediate. = TRUE)
    return(list())
  }
  cv_entry = cv_entry[1, , drop = FALSE]
  ## n-tuples and tables must be JSON arrays, even if they have only one element
  is_tuple = isTRUE(grepl("MS:4000004", cv_entry$is_a, fixed = TRUE)) ## n-tuple

  ## unit: from the CV (only if unambiguous)
  if (is.null(unit)) {
    cv_units = trimws(unlist(strsplit(as.character(cv_entry$has_units), ";", fixed = TRUE)))
    cv_units = cv_units[!is.na(cv_units) & nchar(cv_units) > 0]
    if (length(cv_units) == 1) unit = cv_units
  }
  unit_param = NULL
  if (length(unit) == 1 && !is.na(unit)) unit_param = getUnitTemplate(unit)

  out = lapply(seq_along(qc_names), function(i) {
    v = values[[i]]
    if (!is_valid(v)) return(NULL)
    if (is.list(v)) v = lapply(v, function(col) I(unname(col)))
    else if (is_tuple) v = I(unname(v))
    else v = unname(v)
    m = rmzqc::getQualityMetricTemplate(accession)
    m$value = v
    if (!is.null(unit_param)) m$unit = unit_param$clone() ## a single object (as in the mzQC spec examples; rmzqc::readMZQC() requires this)
    return(m)
  })
  names(out) = as.character(qc_names) ## fc.raw.file might be a factor
  ## remove invalid entries
  out = out[!vapply(out, is.null, logical(1))]
  return(out)
}

#'
#' Collects all 'mzQC' members from each entry in lst_qcMetrics and stores them in an overall mzQC object, which can be written to disk (see writeMZQC()) or augmented otherwise
#'
#' Metrics named by an fc.raw.file are added to the runQuality of this Raw file. Metrics named by a concatenation of fc.raw.files
#' (using ';') are added to the setQuality of these Raw files (all metrics with the same name end up in the same setQuality).
#'
#' @param lst_qcMetrics A list of qcMetric objects which have their mzQC member populated with "MzQCqualityMetric" objects (see qcMetric)
#' @param raw_file_mapping A data.frame with cols 'from', to' and maybe 'best.effort' (if shorting was unsuccessful), as e.g. obtained by a FilenameMapper$raw_file_mapping
#' @return An MzQCmzQC object (root object of an mzQC document)
#' 
#' @export
#' 
assembleMZQC = function(lst_qcMetrics, raw_file_mapping)
{
  out = rmzqc::MzQCmzQC$new(version = "1.0.0", 
                            creationDate = MzQCDateTime$new(), 
                            contactName = Sys.info()["user"], 
                            contactAddress = NA_character_, 
                            description = NA_character_,
                            runQualities = list(),
                            setQualities = list(), 
                            controlledVocabularies = list(rmzqc::getCVInfo(), getUnitOntologyInfo()))

  run_qualities = list()
  set_qualities = list()
  
  for (metric in lst_qcMetrics)
  {
    mzqc_data = metric$mzQC
    if (is.null(mzqc_data)) next
    if (!inherits(mzqc_data, "list")) stop("mzQC member of metric must be of class 'list()'")
    if (length(mzqc_data) == 0) next
    if (any(is.null(names(mzqc_data)))) stop("mzQC member of metric '", metric$qcName, "' is a list, but has no names (must be fc.raw.file names or a concatenation of those)")
    
    ## either an fc.raw.file or a concatenation of them
    ## (iterate by index, since names can be duplicated if a metric reports multiple CV terms for the same Raw file)
    for (idx in seq_along(mzqc_data))
    {
      name = names(mzqc_data)[idx]
      if (name %in% raw_file_mapping$to)
      { ##
        ## runQuality
        ##
        rc = run_qualities[[name]];
        if (is.null(rc)) rc = getRunQualityTemplate(name, raw_file_mapping)
        ## append ...
        l = 1 + length(rc$qualityMetrics)
        rc$qualityMetrics[[l]] = mzqc_data[[idx]]
        ## write back
        run_qualities[[name]] = rc
      } else {
        if (!grepl(";", name, fixed=TRUE)) stop("mzQC metric data must be an fc.raw.file or a contatenation of those using ';'. No ';' found in '", name, "'!")
        ##
        ## setQuality
        ##
        sc = set_qualities[[name]];
        if (is.null(sc)) sc = getSetQualityTemplate(strsplit(name, ";", fixed = TRUE)[[1]], raw_file_mapping)
        ## append ...
        l = 1 + length(sc$qualityMetrics)
        sc$qualityMetrics[[l]] = mzqc_data[[idx]]
        ## write back
        set_qualities[[name]] = sc
      }
    }
    
  }
  ## remove the names from lists (to make it a JSON array; otherwise it would be an object)
  names(run_qualities) = NULL
  names(set_qualities) = NULL
  
  out$runQualities = run_qualities
  out$setQualities = set_qualities
  
  return(out)
}





