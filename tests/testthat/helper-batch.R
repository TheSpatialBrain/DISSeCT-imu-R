# A new empty folder in the session's temporary folder
temp_folder <- function() {
  folder <- tempfile("dissect-")
  dir.create(folder)
  normalizePath(folder, winslash = "/")
}
