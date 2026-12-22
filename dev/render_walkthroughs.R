# Render the walkthroughs: runs the R code blocks of dev/walkthroughs/*.md
# and writes markdowns/*.md, with the console output of each block, and the
# figures in pictures/. Run from the root of DISSeCT-imu-R, with dissect
# installed:
#
#   Rscript dev/render_walkthroughs.R [walkthrough ...] [--data-dir=DIR]
#
# In a template, a line
#   <!-- figure: name.png width height | alternative text -->
# before a code block draws the block's plots into pictures/name.png (pixels)
# and shows the picture after the block. A block that starts with the line
# "# no-output" is run but its output is not shown.

args <- commandArgs(trailingOnly = TRUE)
data_dir <- sub("^--data-dir=", "", grep("^--data-dir=", args, value = TRUE))
if (length(data_dir)) options(dissect.data_dir = data_dir)
which <- grep("^--", args, value = TRUE, invert = TRUE)

templates <- sort(list.files("dev/walkthroughs", pattern = "\\.md$", full.names = TRUE))
if (length(which)) templates <- templates[basename(templates) %in% paste0(which, ".md") | basename(templates) %in% which]
dir.create("markdowns", showWarnings = FALSE)
dir.create("pictures", showWarnings = FALSE)

render <- function(template) {
  lines <- readLines(template)
  env <- new.env(parent = globalenv())
  out <- character(0)
  figure <- NULL
  i <- 1
  while (i <= length(lines)) {
    line <- lines[i]
    if (grepl("^<!-- figure:", line)) {
      m <- regmatches(line, regexec("^<!-- figure: (\\S+) (\\d+) (\\d+) \\| (.*) -->$", line))[[1]]
      figure <- list(file = m[2], width = as.integer(m[3]), height = as.integer(m[4]), alt = m[5])
      i <- i + 1
      next
    }
    if (line == "```R") {
      end <- i + which(lines[(i + 1):length(lines)] == "```")[1]
      code <- lines[(i + 1):(end - 1)]
      show_output <- !identical(code[1], "# no-output")
      if (!show_output) code <- code[-1]
      out <- c(out, "```R", code, "```")
      if (!is.null(figure)) {
        grDevices::png(file.path("pictures", figure$file), width = figure$width, height = figure$height, res = 110)
      }
      message(basename(template), ": block at line ", i)
      printed <- utils::capture.output({
        exprs <- parse(text = code)
        for (e in exprs) {
          res <- withVisible(eval(e, env))
          if (res$visible) print(res$value)
        }
      }, type = "output")
      if (!is.null(figure)) {
        grDevices::dev.off()
        width <- min(800, figure$width)
        out <- c(out, "", "<p align=\"center\">",
                 sprintf("  <img src=\"../pictures/%s\" alt=\"%s\" width=\"%d\" />", figure$file, figure$alt, width),
                 "</p>")
        figure <- NULL
      }
      if (show_output && length(printed)) out <- c(out, "", "``` console", printed, "```")
      i <- end + 1
      next
    }
    out <- c(out, line)
    i <- i + 1
  }
  writeLines(out, file.path("markdowns", basename(template)))
}

for (t in templates) render(t)
