#!/usr/bin/env Rscript
# adopt-doi.R -- add a slug that ALREADY has a DOI to dois.tsv (the master list).
#
# Use this when a DOI was created outside make-dois.R (for example, Rogue Scholar minted one
# for a post it harvested) and you want to keep it for that slug.  Do NOT run make-dois.R for
# such a slug: that would create a second DOI.
#
#   Rscript adopt-doi.R ecpm 10.59350/x5a0t-dh905           dry run: show what would be added
#   Rscript adopt-doi.R ecpm 10.59350/x5a0t-dh905 --write   append one line to dois.tsv
#
# Checks before writing (any failure stops with an error and changes nothing):
#   * dois.tsv exists and has the expected header
#   * post/<slug>/index.qmd exists
#   * the slug is not already in dois.tsv, and the DOI is not already used by any slug
#   * the DOI has the Rogue Scholar form 10.59350/xxxxx-xxxxx (lowercase base32 + 2 digits)
#   * if the commonmeta program is installed, the DOI's checksum is valid
# The file is only ever appended to; existing lines are never changed.  After --write, run
#   Rscript sync-doi-metadata.R --write      and then ./doi-backup

die  <- function(...) { cat("ERROR:", ..., "\n", file = stderr()); quit(save = "no", status = 1) }
args  <- commandArgs(trailingOnly = TRUE)
write <- "--write" %in% args
args  <- args[args != "--write"]
if (length(args) != 2) die("usage: Rscript adopt-doi.R <slug> <doi> [--write]")

slug <- args[1]
doi  <- tolower(sub("^https?://(dx\\.)?doi\\.org/", "", trimws(args[2])))
master <- "dois.tsv"
header <- "slug\tdoi\tcreated_utc\ttitle"

if (!file.exists(master)) die(master, " not found in ", getwd(), " (run this from the blog root)")
if (!grepl("^[A-Za-z0-9._-]+$", slug)) die("slug '", slug, "' has unexpected characters")
qmd <- file.path("post", slug, "index.qmd")
if (!file.exists(qmd)) die(qmd, " not found: the slug must be the post's directory name")

ln <- readLines(master, warn = FALSE, encoding = "UTF-8")
if (!length(ln) || ln[1] != header) die("unexpected header in ", master)
f <- strsplit(ln[-1], "\t", fixed = TRUE)
if (any(lengths(f) < 3)) die("malformed line in ", master)
have_slug <- vapply(f, `[`, "", 1)
have_doi  <- tolower(sub("^https?://(dx\\.)?doi\\.org/", "", vapply(f, `[`, "", 2)))
if (slug %in% have_slug) die("slug '", slug, "' is already in ", master, ": ", have_doi[match(slug, have_slug)])
if (doi %in% have_doi)   die("DOI ", doi, " is already used for slug '", have_slug[match(doi, have_doi)], "'")
if (!grepl("^10\\.59350/[0-9a-z]{5}-[0-9a-z]{3}[0-9]{2}$", doi)) die("'", doi, "' is not of the form 10.59350/xxxxx-xxxxx")

cm <- Sys.which("commonmeta")
if (nzchar(cm)) {
  out <- suppressWarnings(system2(cm, c("decode", paste0("https://doi.org/", doi)), stdout = TRUE, stderr = TRUE))
  if (any(grepl("wrong checksum", out, ignore.case = TRUE))) die("commonmeta reports a wrong checksum for ", doi)
} else cat("note: commonmeta not found, so the DOI checksum was not verified\n")

# title from the post's front matter (plain parse; quotes removed; tabs/newlines flattened)
q <- readLines(qmd, warn = FALSE, encoding = "UTF-8")
e <- which(trimws(q) == "---")
title <- ""
if (length(e) >= 2 && e[1] == 1L) {
  t <- grep("^title:", q[2:(e[2] - 1L)], value = TRUE)
  if (length(t)) {
    title <- trimws(sub("^title:[[:space:]]*", "", t[1]))
    title <- sub("^([\"'])(.*)\\1$", "\\2", title)
  }
}
title <- gsub("[\t\r\n]+", " ", title)
if (!nzchar(title)) cat("note: no title found in the front matter; the title column will be empty\n")

now  <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
line <- paste(slug, doi, now, title, sep = "\t")
cat("last existing line: ", ln[length(ln)], "\n", sep = "")
cat("new line:          ", line, "\n", sep = "")

if (!write) { cat("[dry run] nothing written; add --write to append\n"); quit(save = "no", status = 0) }

raw <- readBin(master, "raw", n = file.size(master))
needs_nl <- length(raw) && raw[length(raw)] != as.raw(0x0a)
con <- file(master, "ab")
writeBin(charToRaw(enc2utf8(paste0(if (needs_nl) "\n" else "", line, "\n"))), con)
close(con)
cat("appended to ", master, " (", length(ln), " -> ", length(ln) + 1L, " lines incl. header)\n", sep = "")
cat("next: Rscript sync-doi-metadata.R --write   then   ./doi-backup\n")
