# Run from the repository root with Rscript project/build-site.R.
# pkgdown renders every top-level Markdown file, including private project notes.
site <- tempfile("segcetera-")
dir.create(site)
sources <- c("DESCRIPTION", "NAMESPACE", "NEWS.md", "_pkgdown.yml",
             "R", "data", "inst", "man", "vignettes", "pkgdown")
stopifnot(all(file.copy(sources, site, recursive = TRUE, copy.date = TRUE)))
dir.create(file.path(site, "src"))
code <- list.files("src", pattern = "^Makevars|\\.(cpp|h)$", full.names = TRUE)
stopifnot(all(file.copy(code, file.path(site, "src"))),
          file.copy("inst/NOTICE.md", site))

# pkgdown copies the logo to the site root and renders articles under articles/.
home <- readLines("README.md", warn = FALSE)
home <- sub('src="man/figures/logo.png"', 'src="logo.png" class="intro-logo"', home, fixed = TRUE)
home <- gsub("vignettes/(articles/)?(segcetera-[a-z-]+)\\.Rmd",
             "articles/\\2.html", home)
home <- sub("inst/NOTICE.md", "NOTICE.html", home, fixed = TRUE)
writeLines(home, file.path(site, "README.md"))

pkgdown::build_site(
  site, preview = FALSE,
  lazy = "--lazy" %in% commandArgs(trailingOnly = TRUE),
  override = list(destination = file.path(getwd(), "docs"))
)
