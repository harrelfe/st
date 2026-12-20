#!/usr/bin/env Rscript
# set-doi-guid.R -- Quarto post-render step that prepares the RSS feed (_site/index.xml) for
# Rogue Scholar.  It
#   1. removes feed items that are not blog posts (talks),
#   2. removes feed items for DRAFT posts, and (single-file renders only) for posts that have no
#      DOI yet, because Rogue Scholar registers anything it finds in the feed and invents its own
#      DOI for a post it does not know,
#   3. removes the "How to cite this article" box from each item (it would become every abstract),
#   4. puts each post's front-matter `description:` at the start of its item (the abstract),
#   5. replaces each post's <guid> (the post URL) with its DOI URL, taken from dois.tsv.
#
# Quarto supplies:  QUARTO_PROJECT_OUTPUT_DIR (default _site)
#                   QUARTO_PROJECT_RENDER_ALL (set on a full-project render)
# Optional:         DOI_DRYRUN=1  leave the feed alone; write index-doi-preview.xml in the project root
#
# Behavior
#   * Only guids of the form  <guid>https://HOST/post/SLUG/</guid>  are touched.  Guids already
#     converted to a DOI are left alone, so running it twice changes nothing.
#   * Full render: if any non-draft post in the feed has no DOI in dois.tsv, the script STOPS
#     (exit 1) before writing anything, so such a post can never be published to Rogue Scholar with a
#     random DOI.  Single-file render: that post is dropped from the feed, with a warning.
#   * A post is a draft if its front matter (between the first two --- lines, which need not be the
#     first lines of the file) contains  draft: true.
#   * Every other byte of the feed outside the changed items is preserved.

die  <- function(...) { cat("ERROR:", ..., "\n", file = stderr()); quit(save = "no", status = 1) }
info <- function(...) cat(..., "\n", sep = "")

outdir <- Sys.getenv("QUARTO_PROJECT_OUTPUT_DIR", "_site")
feed   <- file.path(outdir, "index.xml")
full   <- nzchar(Sys.getenv("QUARTO_PROJECT_RENDER_ALL"))
dry    <- nzchar(Sys.getenv("DOI_DRYRUN"))
master <- "dois.tsv"

if (!file.exists(feed)) quit(save = "no", status = 0)        # e.g. a single-post render: no feed to fix
if (!file.exists(master)) die(master, " not found in ", getwd())

ln <- readLines(master, warn = FALSE, encoding = "UTF-8")
if (!length(ln) || ln[1] != "slug\tdoi\tcreated_utc\ttitle") die("unexpected header in ", master)
f <- strsplit(ln[-1], "\t", fixed = TRUE)
if (any(lengths(f) < 3)) die("malformed line in ", master)
slug <- vapply(f, `[`, "", 1)
doi  <- tolower(sub("^https?://(dx\\.)?doi\\.org/", "", vapply(f, `[`, "", 2)))
if (anyDuplicated(slug) || anyDuplicated(doi)) die("duplicate slug or DOI in ", master)
if (any(!grepl("^10\\.[0-9]{4,9}/[0-9a-z]{5}-[0-9a-z]{3}[0-9]{2}$", doi))) die("malformed DOI in ", master)
map <- setNames(doi, slug)

raw <- readBin(feed, "raw", n = file.size(feed))
x   <- rawToChar(raw); Encoding(x) <- "UTF-8"

# 1. Drop every feed item whose <link> is not under /post/ (e.g. talks): Rogue Scholar registers
# everything in the feed permanently, and only blog posts belong there.  Items without a
# <link> are kept.  Bytes outside the dropped items are untouched.
st <- gregexpr("<item>",  x, fixed = TRUE, useBytes = TRUE)[[1]]
en <- gregexpr("</item>", x, fixed = TRUE, useBytes = TRUE)[[1]]
n_dropped <- 0L
if (st[1] > 0 && length(st) == length(en) && all(en > st) && all(st[-1] > en[-length(en)])) {
  keep <- rep(TRUE, length(raw))
  for (i in seq_along(st)) {
    it <- rawToChar(raw[st[i]:(en[i] + 6L)]); Encoding(it) <- "UTF-8"
    lk <- regmatches(it, regexpr("<link>[^<]*</link>", it, useBytes = TRUE))
    if (length(lk) && !grepl("/post/", lk, fixed = TRUE)) {
      a <- st[i]
      while (a > 1 && raw[a - 1] %in% as.raw(c(0x20, 0x09))) a <- a - 1L      # indentation before <item>
      b <- en[i] + 6L
      if (b < length(raw) && raw[b + 1] == as.raw(0x0a)) b <- b + 1L           # newline after </item>
      keep[a:b] <- FALSE; n_dropped <- n_dropped + 1L
    }
  }
  if (n_dropped) {
    raw <- raw[keep]
    x   <- rawToChar(raw); Encoding(x) <- "UTF-8"
  }
} else if (st[1] > 0) warning("feed <item> tags are not well paired; non-post items were not filtered", call. = FALSE)

# 2. Never leave a draft, or a post that has no DOI in dois.tsv, in the feed.  Rogue Scholar
# registers everything it finds there permanently and invents its own DOI for an unknown post.
# Drafts are always dropped.  A non-draft post with no DOI is dropped on a single-file render
# (with a warning); on a full render it is kept so that the check further down stops the build.
is_draft <- function(slug) {
  q <- file.path("post", slug, "index.qmd")
  if (!file.exists(q)) return(FALSE)
  l <- readLines(q, warn = FALSE, encoding = "UTF-8")
  e <- which(trimws(l) == "---")          # the front matter is between the first two --- lines,
  if (length(e) < 2) return(FALSE)        # wherever the first one is (it need not be line 1)
  any(grepl("^draft:[[:space:]]*(true|yes)([[:space:]]+#.*)?[[:space:]]*$",
            trimws(l[(e[1] + 1L):(e[2] - 1L)]), ignore.case = TRUE))
}
Encoding(x) <- "UTF-8"
its <- regmatches(x, gregexpr("(?s)[ \t]*<item>.*?</item>\n?", x, perl = TRUE))[[1]]
n_draft <- 0L; n_nodoi <- 0L
if (length(its)) {
  sl <- sub("(?s).*<link>[^<]*/post/([^/<]+)/?</link>.*", "\\1", its, perl = TRUE)
  sl[sl == its] <- NA_character_
  drf  <- !is.na(sl) & vapply(ifelse(is.na(sl), "", sl), is_draft, TRUE)
  nodoi <- !is.na(sl) & !drf & !(sl %in% names(map)) & !full
  if (any(drf) || any(nodoi)) {
    if (any(nodoi)) warning("removed from the feed (no DOI in ", master, "): ", paste(sl[nodoi], collapse = ", "), call. = FALSE)
    its2 <- its; its2[drf | nodoi] <- ""
    regmatches(x, gregexpr("(?s)[ \t]*<item>.*?</item>\n?", x, perl = TRUE)) <- list(its2)
    n_draft <- sum(drf); n_nodoi <- sum(nodoi)
  }
}
if (n_draft) info("feed: dropped ", n_draft, " draft post(s)")

# 3. Remove the "How to cite this article" box (added by cite-box.lua) from the feed items.  It is
# useful on the web page, but Rogue Scholar builds each record's abstract from the start of the
# item text, so leaving it in puts the citation into every abstract.  The pages are not touched.
pat_cb <- "(?s)<div class=\"cite-box\">\\s*<div class=\"cite-box-title\">.*?</div>\\s*<p>.*?</p>\\s*</div>\\s*"
n_cite <- length(gregexpr(pat_cb, x, perl = TRUE, useBytes = TRUE)[[1]])
if (gregexpr(pat_cb, x, perl = TRUE, useBytes = TRUE)[[1]][1] < 0) n_cite <- 0L
x <- gsub(pat_cb, "", x, perl = TRUE, useBytes = TRUE)

# 4. Put each post's front-matter `description:` at the start of its feed item.  Quarto's full-text
# feed carries only the rendered body, so without this Rogue Scholar builds the abstract from
# whatever the post happens to start with.  Posts with no description are left alone, and items
# that already have the abstract paragraph are skipped, so a second run changes nothing.
Encoding(x) <- "UTF-8"
get_desc <- function(slug) {
  q <- file.path("post", slug, "index.qmd")
  if (!file.exists(q)) return("")
  l <- readLines(q, warn = FALSE, encoding = "UTF-8")
  e <- which(trimws(l) == "---")
  if (length(e) < 2) return("")
  d <- tryCatch(yaml::yaml.load(paste(l[(e[1] + 1L):(e[2] - 1L)], collapse = "\n"))$description,
                error = function(err) NULL)
  if (!is.character(d) || length(d) != 1L) return("")
  d <- gsub("---", "—", d, fixed = TRUE); d <- gsub("--", "–", d, fixed = TRUE)
  d <- gsub("&", "&amp;", d, fixed = TRUE); d <- gsub("<", "&lt;", d, fixed = TRUE); d <- gsub(">", "&gt;", d, fixed = TRUE)
  trimws(gsub("[[:space:]]+", " ", d))
}
n_abs <- 0L
its <- regmatches(x, gregexpr("(?s)<item>.*?</item>", x, perl = TRUE))[[1]]
if (length(its)) {
  new <- vapply(its, function(it) {
    sl <- sub("(?s).*<link>[^<]*/post/([^/<]+)/?</link>.*", "\\1", it, perl = TRUE)
    if (identical(sl, it) || grepl('class="abstract-feed"', it, fixed = TRUE)) return(it)
    d <- get_desc(sl)
    if (!nzchar(d)) return(it)
    # insert by position (not with sub's replacement string): works in any locale, whatever is in d
    m   <- regexpr("<description><!\\[CDATA\\[\\s*", it, perl = TRUE)
    cut <- m[1] + attr(m, "match.length") - 1L
    if (m[1] < 0) return(it)
    n_abs <<- n_abs + 1L
    paste0(substr(it, 1L, cut), "<p class=\"abstract-feed\">", d, "</p>\n", substr(it, cut + 1L, nchar(it)))
  }, "", USE.NAMES = FALSE)
  regmatches(x, gregexpr("(?s)<item>.*?</item>", x, perl = TRUE)) <- list(new)
}

# 5. Replace each post's <guid> (the post URL) with its DOI URL.
n_doi_before <- length(regmatches(x, gregexpr("<guid>https://doi.org/", x, fixed = TRUE, useBytes = TRUE))[[1]])

pat <-"<guid>[^<]*/post/[^/<]+/?</guid>"
g   <- unique(regmatches(x, gregexpr(pat, x, useBytes = TRUE))[[1]])
s   <- sub("^<guid>.*/post/([^/<]+)/?</guid>$", "\\1", g)
have <- s %in% names(map)

if (any(!have)) {
  msg <- paste0(sum(!have), " post(s) in the feed have no DOI in ", master, ": ", paste(s[!have], collapse = ", "))
  if (full) die(msg, "\nNothing was changed.  Run: Rscript make-dois.R --write")
  warning(msg, call. = FALSE)
}
for (i in which(have)) {
  x <- sub(g[i], sprintf("<guid>https://doi.org/%s</guid>", map[[s[i]]]), x, fixed = TRUE)
}

out <- if (dry) "index-doi-preview.xml" else feed
writeBin(charToRaw(x), out)
info("guid -> DOI: removed ", n_cite, " cite box(es); added ", n_abs, " abstract(s); dropped ", n_dropped, " non-post item(s) and ",
     n_draft, " draft(s); replaced ", sum(have), " post guid(s); ", n_doi_before, " were already DOIs; ",
     length(regmatches(x, gregexpr("<guid>", x, fixed = TRUE, useBytes = TRUE))[[1]]), " guid(s) total in the feed",
     if (dry) paste0("  [DRY RUN: wrote ", out, "]") else "")
