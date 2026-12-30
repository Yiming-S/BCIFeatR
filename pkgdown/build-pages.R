# Run from the package root. CI passes the exact pushed commit.
# Rscript --vanilla pkgdown/build-pages.R HEAD
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2, length(args) == 1L || args[2] == "--preview")
preview <- length(args) == 2L
stopifnot(file.exists("pkgdown/index.md"), file.exists("_pkgdown.yml"))
ref <- system2("git", c("rev-parse", "--verify", "--end-of-options",
                        shQuote(paste0(args[1], "^{commit}"))), stdout = TRUE)
stopifnot(length(ref) == 1L, grepl("^[0-9a-f]{40}$", ref))

work <- tempfile("pages-")
dir.create(work)
release <- file.path(work, "release")
archive <- file.path(work, "source.tar")
inputs <- c("DESCRIPTION", "NAMESPACE", "LICENSE", "LICENSE.md", "NEWS.md",
            "R", "inst", "man", "vignettes")
# During a local preview the published site keeps its own method descriptions.
templates <- file.path("pkgdown", c("index.md", "ALGORITHM_SELECTION_GUIDE.md", "benchmarks.md"))
stopifnot(system2("git", c("archive", "-o", shQuote(archive), ref, inputs,
                           if (preview) templates)) == 0L)
utils::untar(archive, exdir = release)
version_of <- function(src) unname(read.dcf(file.path(src, "DESCRIPTION"), "Version")[1])
published <- version_of(release)
local <- version_of(".")
if (preview) stopifnot(package_version(local) > package_version(published))
url <- sub("/$", "", yaml::read_yaml("_pkgdown.yml")$url)
out <- file.path(work, "docs")
# Advance this only after a verified rerun. Package releases can reuse a
# benchmark while keeping its measured version visible on both pages.
benchmark_release <- "0.4.1"

# Keep each search confined to its own version. Redirect stubs sometimes
# contribute empty entries with no path to pkgdown 2.1.1's search index.
finish_site <- function(dir, base, benchmark_csv, version) {
  path <- file.path(dir, "search.json")
  entries <- jsonlite::read_json(path)
  entries <- Filter(function(x) is.character(x$path) && nzchar(x$path), entries)
  # pkgdown appends the heading id to search results, even for a page-level hit.
  entries <- lapply(entries, function(x) {
    if (is.null(x$id)) x$id <- "main"
    x
  })
  stopifnot(length(entries) > 0L, all(startsWith(vapply(entries, "[[", "", "path"), base)))
  jsonlite::write_json(entries, path, auto_unbox = TRUE, null = "null")

  path <- file.path(dir, "sitemap.xml")
  loc <- xml2::xml_find_all(xml2::read_xml(path), "//*[local-name()='loc']")
  urls <- sub("/index[.]html$", "/", xml2::xml_text(loc))
  urls <- urls[!grepl("/404[.]html$|/reference/dot-", urls)]
  stopifnot(base %in% urls, all(startsWith(urls, base)))
  writeLines(c('<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">',
               sprintf("<url><loc>%s</loc></url>", c(base, setdiff(urls, base))),
               "</urlset>"), path)
  assets <- file.path(dir, "benchmarks")
  dir.create(assets, showWarnings = FALSE)
  stopifnot(file.copy(c(benchmark_csv, "pkgdown/benchmark.js", "pkgdown/benchmark.css"),
                      assets, overwrite = TRUE))
  asset_url <- function(file) paste0("benchmarks/", file, "?v=", version)
  for (page in c("index.html", "ALGORITHM_SELECTION_GUIDE.html", "benchmarks.html")) {
    path <- file.path(dir, page)
    doc <- xml2::read_html(path, options = c("RECOVER", "NOERROR", "NOWARNING"))
    head <- xml2::xml_find_first(doc, "//head")
    xml2::xml_remove(xml2::xml_find_all(head, "./link[@rel='canonical']"))
    href <- if (page == "index.html") base else paste0(base, page)
    xml2::xml_add_child(head, "link", rel = "canonical", href = href)
    if (page == "index.html") {
      figure <- xml2::xml_find_first(doc, "//div[@class='float']/img")
      if (!inherits(figure, "xml_missing")) {
        xml2::xml_add_parent(figure, "a", href = xml2::xml_attr(figure, "src"))
      }
    } else {
      # These pages come from the site templates in pkgdown/.
      xml2::xml_remove(xml2::xml_find_all(doc,
        sprintf("//small[.//a[contains(@href,'/%s')]]", sub("[.]html$", ".md", page))))
      if (page == "benchmarks.html") {
        panel <- xml2::xml_find_all(doc, "//*[@id='benchmark-results']")
        static_rows <- xml2::xml_find_all(doc, "//*[@id='benchmark-fallback']//tbody/tr")
        stopifnot(length(panel) == 1L, length(static_rows) == 20L,
                  xml2::xml_attr(panel, "data-summary") == "benchmarks/summary.csv")
        xml2::xml_set_attr(panel, "data-version", version)
        xml2::xml_set_attr(panel, "data-summary", asset_url("summary.csv"))
        xml2::xml_add_child(head, "link", rel = "stylesheet", href = asset_url("benchmark.css"))
        xml2::xml_add_child(head, "script", src = asset_url("benchmark.js"), defer = "defer")
      }
      summary <- xml2::xml_text(xml2::xml_find_first(doc, "(//main//p)[1]"), trim = TRUE)
      xml2::xml_remove(xml2::xml_find_all(head, "./meta[@name='description' or @property='og:description']"))
      xml2::xml_add_child(head, "meta", name = "description", content = summary)
      xml2::xml_add_child(head, "meta", property = "og:description", content = summary)
    }
    xml2::write_html(doc, path, options = character())
  }
}

build <- function(src, dev = FALSE) {
  published_preview <- preview && !dev
  measured <- benchmark_release
  if (published_preview && package_version(published) < package_version(measured)) {
    measured <- published
  }
  benchmark_dir <- file.path("benchmarks", paste0("defaults-", measured))
  source(file.path(benchmark_dir, "render.R"), local = TRUE)
  stopifnot(identical(benchmark_csv, file.path(benchmark_dir, "summary.csv")),
            identical(unique(read.csv(benchmark_csv, stringsAsFactors = FALSE)$version), measured))
  if (!published_preview) check_benchmark_readme()
  template_dir <- if (published_preview) file.path(src, "pkgdown") else "pkgdown"
  override <- list(destination = out, repo = list(branch = ref))
  home <- readLines(file.path(template_dir, "index.md"))
  if (dev) {
    override$development <- list(mode = "devel")
    override$repo <- list(url = list(home = "https://github.com/Yiming-S/BCIFeatR/",
                                     issue = "https://github.com/Yiming-S/BCIFeatR/issues/"))
    home[home == "<!-- version -->"] <- sprintf(
      '<div class="preview-note">Version %s (preview) · <a href="%s/">GitHub installs %s</a></div>',
      local, url, published)
    install <- sprintf(paste0("The [GitHub installation instructions](%s/#installation) ",
      "install BCIFeatR %s. This preview documents %s. ",
      "See the [version history](news/index.html) for changes."), url, published, local)
  } else {
    home[home == "<!-- version -->"] <- paste("Version", published)
    i <- grep("^\\[!\\[R version", home)
    badge <- "https://github.com/Yiming-S/BCIFeatR/actions/workflows/R-CMD-check.yaml"
    home[i] <- paste(sprintf("[![Tests](%s/badge.svg?branch=main)](%s)", badge, badge), home[i])
    install <- paste(c("Use R 4.0 or later. The installer includes the required dependency `gsignal`.",
      "", "```r", 'if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")',
      'remotes::install_github("Yiming-S/BCIFeatR")', 'library(BCIFeatR)',
      'packageVersion("BCIFeatR")', "```"), collapse = "\n")
  }
  if (preview) {
    switcher <- if (dev) list(text = paste("Main", published), href = paste0(url, "/")) else
      list(text = paste("Preview", local), href = paste0(url, "/dev/"))
    override$navbar <- list(components = list(versions = switcher))
  }
  home[home == "<!-- install -->"] <- install
  highlights <- benchmark_highlights()
  stopifnot(grepl(paste("BCIFeatR", measured), highlights, fixed = TRUE))
  home[home == "<!-- benchmarks -->"] <- highlights
  home[home == "<!-- example -->"] <- paste(readLines("pkgdown/quick-start.R"), collapse = "\n")
  dir.create(file.path(src, "pkgdown"), showWarnings = FALSE)
  stopifnot(file.copy(c("_pkgdown.yml", file.path(template_dir, "ALGORITHM_SELECTION_GUIDE.md")), src),
            file.copy("pkgdown/extra.css", file.path(src, "pkgdown")))
  writeLines(home, file.path(src, "pkgdown/index.md"))
  comparison <- readLines(file.path(template_dir, "benchmarks.md"))
  comparison <- gsub("{{version}}", measured, comparison, fixed = TRUE)
  stopifnot(any(grepl(paste("BCIFeatR", measured), comparison, fixed = TRUE)))
  comparison[comparison == "<!-- benchmark table -->"] <- paste(benchmark_table(), collapse = "\n")
  writeLines(comparison, file.path(src, "benchmarks.md"))

  # Render the figure and all examples with the same package in an isolated library.
  withr::local_temp_libpaths()
  lib <- .libPaths()[1]
  utils::install.packages(src, lib = lib[1], repos = NULL, type = "source", quiet = TRUE)
  callr::r(function(src, lib, version) {
    stopifnot(packageVersion("BCIFeatR", lib.loc = lib) == version)
    source("pkgdown/quick-start.R", local = TRUE)
    stopifnot(packageVersion("BCIFeatR") == version)
    source("pkgdown/cover.R", local = TRUE)
    draw_cover(before, after, y[25:36], file.path(src, "man/figures/csp-example.svg"))
  }, args = list(src, lib[1], version_of(src)))
  pkg <- pkgdown::as_pkgdown(src, override = override)
  pkgdown::build_site(pkg, preview = FALSE, install = FALSE, new_process = TRUE)
  finish_site(pkg$dst_path, paste0(url, if (dev) "/dev/" else "/"), benchmark_csv, measured)
  required <- c("index.html", "reference/index.html", "reference/csp_msvar_train.html",
                "articles/mi-decoding.html", "reference/figures/csp-example.svg",
                "ALGORITHM_SELECTION_GUIDE.html", "news/index.html", "authors.html",
                "benchmarks.html", "benchmarks/summary.csv", "benchmarks/benchmark.js",
                "benchmarks/benchmark.css")
  if (package_version(version_of(src)) >= "0.4.0") {
    required <- c(required, "reference/filter_bank_features.html",
                  "reference/mf_train.html", "reference/predict.mf.html")
  }
  stopifnot(all(file.exists(file.path(pkg$dst_path, required))))
  text <- xml2::xml_text(xml2::read_html(file.path(pkg$dst_path, "index.html")))
  stopifnot(grepl(paste("Version", version_of(src)), text, fixed = TRUE))
}
build(release)
if (preview) {
  dev <- file.path(work, "preview")
  dir.create(dev)
  stopifnot(file.copy(inputs, dev, recursive = TRUE))
  build(dev, TRUE)
} else {
  # Keep links to the former 0.3.7 preview useful without indexing a second site.
  pages <- setdiff(list.files(out, pattern = "[.]html$", recursive = TRUE), "404.html")
  for (page in pages) {
    dest <- file.path(out, "dev", page)
    fs::dir_create(dirname(dest))
    target <- paste0(url, "/", sub("(^|/)index[.]html$", "\\1", page))
    writeLines(c('<!doctype html><html lang="en"><head><meta charset="utf-8">',
      '<title>BCIFeatR documentation</title><meta name="robots" content="noindex">',
      sprintf('<link rel="canonical" href="%s">', target),
      sprintf('<meta http-equiv="refresh" content="0; url=%s"></head>', target),
      sprintf('<body><a href="%s">Open the current documentation</a></body></html>', target)), dest)
  }
}
stopifnot(file.create(file.path(out, ".nojekyll")))
# Only replace a previously generated site. Keep the prior tree until the copy succeeds.
if (dir.exists("docs")) {
  stopifnot(file.exists("docs/pkgdown.yml"), file.exists("docs/.nojekyll"),
            !nzchar(Sys.readlink("docs")))
  fs::file_move("docs", file.path(work, "previous"))
}
tryCatch(fs::dir_copy(out, "docs"), error = function(e) {
  if (dir.exists("docs")) fs::file_move("docs", file.path(work, "incomplete"))
  if (dir.exists(file.path(work, "previous"))) fs::file_move(file.path(work, "previous"), "docs")
  stop(e)
})
message("Built docs/ from ", ref, if (preview) paste(" with preview", local))
