# Public CDC transport files only. Each file is verified before use.
obtain_files <- function(offline = FALSE, cache = "data") {
  if (!"sha256sum" %in% getNamespaceExports("tools"))
    stop("Please use R 4.5 or newer with tools::sha256sum.")
  src <- read.csv("sources.csv", stringsAsFactors = FALSE)
  stopifnot(nrow(src) == 18L, all(table(src$year, src$component) == 1),
            !anyDuplicated(src$filename), all(basename(src$url) == src$filename),
            all(grepl("^https://wwwn[.]cdc[.]gov/", src$url)))
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  options(timeout = max(getOption("timeout"), 180))
  src$local <- file.path(cache, src$filename)
  for (i in seq_len(nrow(src))) {
    dest <- src$local[i]
    if (!file.exists(dest)) {
      if (offline) stop("Offline mode requires ", dest)
      message("Downloading ", src$filename[i])
      part <- tempfile(tmpdir = cache)
      for (attempt in 1:3) {
        ok <- tryCatch(download.file(src$url[i], part, mode = "wb", quiet = TRUE) == 0,
                       error = function(e) FALSE)
        if (ok && identical(unname(tools::sha256sum(part)), src$sha256[i])) break
        if (attempt == 3) stop("No verified download for ", src$url[i],
                               ". See sources.csv and README.md for manual caching.")
        Sys.sleep(attempt)
      }
      if (!file.rename(part, dest)) stop("Could not save ", dest)
    }
    if (!identical(unname(tools::sha256sum(dest)), src$sha256[i]))
      stop("Source differs from the audited file: ", dest, ". Check the release before proceeding.")
  }
  message("Verified 18 CDC files.")
  src
}
