# fharrell.com (Statistical Thinking): DOI / Rogue Scholar workflow

**Status (2026-11-13).** 77 posts have permanent DOIs (prefix 10.59350). The blog is on the production Rogue Scholar site (<https://rogue-scholar.org/communities/fharrell>), the DOIs are registered and active, and each resolves to `https://www.fharrell.com/post/<slug>/`. The deployed site was verified with `check-live.sh` (ALL OK). New posts are registered automatically from the feed. Martin Fenner (martin@front-matter.de) is making Frank the owner of the Rogue Scholar community, which allows changing community settings such as the logo.

**Pending:** ask Martin to refresh the 77 existing records after the feed changes described below, then re-test the ecdf DOI in Zotero.

Project root: `~/i/R/blog/q` (all commands below run from there).

---

## 1. Publishing a new post: step by step

### 1.1 Draft and preview

- The article lives in `post/<slug>/index.qmd` (or another `index.*`). The **slug is the directory name**, and it never changes once published.
- Keep `draft: true` in the article until it is really ready to publish. `_quarto.yml` has `draft-mode: unlinked`, so drafts are rendered into the site but are not linked anywhere; only someone who knows the slug can find them.
- Give the post a **full `author:` list** (there is no shared default) and a **`description:`** (see section 4).
- To preview: open `_site/index.html`, or change the URL to `_site/post/<slug>/index.html`.
- `post/_metadata.yml` has `freeze: true`. Once a post has been rendered, a **whole-project render does not re-run its R code and does not pick up later edits to its `.qmd`** (it reuses the saved copy in `_freeze/`). To apply an edit to a post that has R code, render that one file (see 1.5). A post with no R code has nothing frozen, so any render picks up its edits.

### 1.2 Publish: generate the permanent DOI

When the post is ready, change `draft: true` to `draft: false`, then:

1. `wc -l dois.tsv`
2. `Rscript make-dois.R` (dry run)
3. `Rscript make-dois.R --write` (adds one line to `dois.tsv`)
4. `wc -l dois.tsv` (should be one more than in step 1)
5. `Rscript sync-doi-metadata.R` (dry run)
6. `Rscript sync-doi-metadata.R --write` (creates or updates `post/<slug>/_metadata.yml` with `doi: "..."`)
7. **Render the whole project from the blog root:** `quarto render`. Check the summary line printed by `set-doi-guid.R`, for example `removed 77 cite box(es); added 76 abstract(s); dropped 29 non-post item(s); replaced 77 post guid(s)` (the numbers grow as posts are added). A full render stops with an error if any post in the feed has no DOI, which is why it is the safer render for publishing. A brand-new post has nothing frozen yet, so this render runs its R code once.
8. `./doi-backup` (copies `dois.tsv` to `~/i/Backups/dois-YYYY-MM-DD.tsv`)
9. `git add dois.tsv && git commit -m "add DOI" && gpush`. Also commit the new post folder, including `post/<slug>/_metadata.yml`, either in the same commit or in another.
10. Deploy as usual.
11. `zsh check-live.sh` (run with `zsh`, not `sh`). It checks the live feed and, for every slug in `dois.tsv`, that the page loads, has the canonical link, `citation_doi` tag and cite box, that the feed carries the DOI as the item's guid, and that `doi.org/<doi>` redirects to the post. Expect `ALL OK`; an occasional HTTP `000` is a dropped connection, so rerun.

### 1.3 Feed sanity checks (optional, after step 7)

```
grep -c '<guid>https://doi.org/10.59350/' _site/index.xml
grep -c '<guid>' _site/index.xml
grep -c 'test-one' _site/index.xml
grep -c 'BY-SA' _site/index.xml
```

The first two counts should be equal (the number of posts). The last two should be `0` (no test post, and the license must be CC BY, not BY-SA).

### 1.4 After the post is published

- New posts are registered by Rogue Scholar automatically from the feed.
- If a published post is **updated** and needs re-archiving, send Martin a short message. The feed carries no updated date, so he cannot detect the change himself. The same applies to corrections of registered metadata. A one-word typo fix is usually not worth a message; a content correction is.

### 1.5 Fixing a typo (or other edit) in an already published post

The DOI, the slug and the URL do not change, so there is nothing to do with `dois.tsv`. From the blog root:

1. Edit `post/<slug>/index.qmd`.
2. Render just that article: `quarto render post/<slug>/index.qmd`. This is required for a post with R code, because `freeze: true` makes a whole-project render ignore the edit. It also regenerates the listing pages and `index.xml`, and `set-doi-guid.R` runs afterwards. Check its summary line (still `replaced 77 post guid(s)`, or the current count). A single-file render only warns about a missing DOI, so the post must already have its DOI, which a published post does.
3. **The render re-runs the post's R code**, so check that nothing but the text changed: `git status` and `git diff --stat`. Random numbers, package updates or dates in the code can change figures or printed results. Look at the post's `index_files/` images and `_freeze` files. If outputs changed unexpectedly, decide whether that is acceptable; a post that uses random numbers should set a seed.
4. Commit and push; deploy as usual.
5. Confirm the fix is live: `curl -s https://www.fharrell.com/post/<slug>/ | grep -c 'the corrected phrase'`. (`zsh check-live.sh` also works but checks all posts.)
6. Tell Martin only if the change matters for the archived copy (1.4).

---

## 2. How the pieces fit

### 2.1 Feed and site configuration

- `_quarto.yml`: `website: site-url: https://www.fharrell.com`; `canonical-url: true` (under `format: html:`, not `website:`); the filter `- at: pre-quarto, path: cite-box.lua`; and `post-render: Rscript set-doi-guid.R`, followed by `syncdir _site/ /Users/harrelfe/web/blog`.
- `index.qmd` (blog root): the post listing has `feed: type: full, items: 1000`. `feed: false` was also added for the talk listing (and in `talk/index.qmd`), but Quarto ignores it and still puts talks in the feed. `set-doi-guid.R` therefore removes talks from `index.xml`.
- `post/_metadata.yml`: `freeze: true`, `google-scholar: false` (`true` crashed bibliography generation), license CC BY, and the `citation:` block (`type: webpage`, `container-title: "Statistical Thinking"`). There is deliberately **no** `author:` here.

### 2.2 Scripts (blog root)

| File | Purpose |
|---|---|
| `make-dois.R` | Dry run by default; `--write` appends new slugs to `dois.tsv`. Uses commonmeta, self-tests the DOI checksum. |
| `sync-doi-metadata.R` | Copies each DOI from `dois.tsv` into `post/<slug>/_metadata.yml` (rules in 2.3). |
| `check-dois-append-only.sh` | Git pre-commit hook: `dois.tsv` may only grow. |
| `cite-box.lua` | Pre-quarto filter: the "How to cite this article" box and the citation head tags (2.4). |
| `set-doi-guid.R` | Post-render feed fixer (2.5). |
| `check-live.sh` | Post-deploy verification (step 11). |
| `doi-backup` | Backs up `dois.tsv` to `~/i/Backups`. |
| `adopt-doi.R` | `Rscript adopt-doi.R <slug> <doi> [--write]`: adds a slug that already has a DOI (for example one Rogue Scholar created) to `dois.tsv`. Use it instead of `make-dois.R` for such a slug (section 7). |
| `add-orcid.R`, `add-default-author.R` | One-time scripts, already used. ORCID was added to the 72 posts Frank wrote or co-wrote. |

### 2.3 What `sync-doi-metadata.R` does

For each post listed in `dois.tsv` that has a post folder, it checks `post/<slug>/_metadata.yml`:

- **File missing:** creates it containing one line, `doi: "10.59350/xxxxx-xxxxx"`.
- **File exists with no `doi`:** appends that one line (adding a newline first if the file didn't end with one). Other settings in the file are left alone.
- **File already has the same DOI:** does nothing.
- **File has a different DOI:** changes nothing and reports a conflict. `dois.tsv` is the master, so fix the post file by hand.

### 2.4 The "How to cite" box and citation tags (`cite-box.lua`)

The filter (`filters: - at: pre-quarto, path: cite-box.lua` in `_quarto.yml`) runs on every page in the project but only acts on pages that have a `doi`. The DOI comes from `post/<slug>/_metadata.yml`, which `sync-doi-metadata.R --write` fills in from `dois.tsv`.

- It builds the citation line from the post's title, date and authors, plus the DOI link, in the form "Levy DG, Steyerberg E (2018). Title. Statistical Thinking. https://doi.org/...". The blog name "Statistical Thinking" is fixed in the filter. (The `citation:` block in `post/_metadata.yml` is used by Quarto itself for the BibTeX and attribution at the bottom of the page, not by this filter.)
- It puts the blue box (CSS in `h.css`) at the top of the page and adds head tags: `citation_title`, one `citation_author` per author, `citation_publication_date`, `citation_doi`, `DC.identifier` and `citation_abstract_html_url`.
- **Authors are read from the post's own `.qmd` file on disk**, not from the pandoc copy, which may be an older frozen version. A name field containing "A and B" is split into two authors.

### 2.5 What `set-doi-guid.R` does to `_site/index.xml`

1. Drops every item whose link is not under `/post/` (talks).
   Also drops items for posts with `draft: true`, and, on a single-file render, items for posts that have no DOI yet (the "draft guard", section 7). Drafts are otherwise in the feed, and Rogue Scholar registers anything it finds there.
2. Removes the cite box from each item. It is useful on the web page, but Rogue Scholar builds each abstract from the start of the item text, so the box would become the start of every abstract.
3. Inserts each post's front-matter `description:` as the first paragraph of its item (`<p class="abstract-feed">`). Quarto's full-text feed carries only the rendered body, not the description.
4. Replaces each `<guid>` (the post URL) with `https://doi.org/<doi>`. This DOI URL is what Rogue Scholar uses as the post's permanent identifier.

A full render stops with exit 1 if any post has no DOI. The script is idempotent: running it twice changes nothing.

---

## 3. Hard rules

- **Never rename a slug.** A DOI, once generated for a slug, never changes.
- **`dois.tsv` is append-only** (columns: slug, doi, created_utc, title). The pre-commit hook enforces it. Back it up after every addition.
- **The canonical host is `www.fharrell.com`.**
- **Avoid re-running R code in published posts** (`freeze: true`). The only time it should run again is when you deliberately re-render one post to apply an edit (1.5); then check that its outputs did not change.
- Posts are licensed **CC BY 4.0** (Rogue Scholar requires CC BY).
- **Every post has its own complete `author:` list.** Quarto concatenates the `author:` list from `post/_metadata.yml` with the post's own list, which had added Frank Harrell to guest posts, so the shared default was removed.
  - Guest authors with a middle name or compound family name must be written `name: {given: Drew Griffin, family: Levy}`. Otherwise Quarto splits at the first space and puts "Griffin Levy" in the family name.
  - Write each author as a separate entry; do not use "A and B" in one `name:`.

---

## 4. What Rogue Scholar and Crossref do with the posts

- Rogue Scholar reads the RSS feed (`_site/index.xml`), archives the posts, and registers the DOIs with Crossref. Corrections to registered records go through Martin.
- **Abstracts** come from the start of the feed item text, truncated near 500 characters. Put the key sentence first in each `description:`. Updating the abstract of an existing record requires Martin to re-import.
- Crossref registers the posts as "posted content": the blog title ("Statistical Thinking") is in `group-title`, the publisher and institution are "Front Matter", and `container-title` is empty. **Zotero's DOI import therefore shows Blog Title = "Front Matter".** Edit it by hand. It cannot be fixed on our side.
- A post that is updated after publication keeps its DOI; tell Martin so it can be re-archived (1.4).

---

## 5. Gotchas

- **macOS:** BSD `grep` has no `-P` and limits `\{n,m\}` repetition to 255. Interactive zsh does not treat `#` as a comment on the command line. Run scripts with `zsh`, not `sh` (`sh` lacks `< <(...)`).
- **Quarto:** `canonical-url` belongs under `format: html:` and needs `site-url`. Rendering one post still regenerates the listing pages and the feed, and `set-doi-guid.R` runs afterwards; the difference from a full render is that a missing DOI only warns instead of stopping the render.
- **Git and iCloud:** the repository lives in iCloud Drive, which risks duplicate files named "... 2" (for example `_site/post 2`, `talk 2`, `site_libs 2`; these should be cleaned up). A stale `.git/index.lock` makes git show every file as a staged deletion plus untracked; fix it by moving the lock aside and running `git reset`.
- `_book` in another repo (the R Workflow book): tracked files ignore `.gitignore`; use `git rm -r --cached` and check with `git check-ignore --no-index -v`.

---

## 6. Open items

- Email Martin: refresh the 77 records' abstracts (cite box removed, descriptions added) and the author lists of the guest posts. Ask what the earlier "minor issues with the content" were, and how the DOI-to-archive redirect is triggered.
- Re-add the ecdf DOI in Zotero after the refresh and check the abstract and authors.
- Fix the `ormll` post before editing it.
- Consider moving the repository out of iCloud Drive; clean up the "... 2" duplicates.

---

## 7. Steps to Take When a Draft Post is Prematurely Given a DOI by Rogue Scholar

**What happens.** Quarto puts draft posts in the RSS feed. If a draft is in the feed that Rogue Scholar reads, and it has no DOI in `dois.tsv`, Rogue Scholar registers it and creates its own DOI. You hear about it from an email (ORCID, for example) saying a DOI was created for a post you have not published. This happened with `ecpm` (DOI `10.59350/x5a0t-dh905`) in December 2026, after a single-file render (`quarto render index.qmd` in the post folder) deployed the draft.

In the commands below, replace `<slug>` with the post's folder name and `<doi>` with the new DOI, written without `https://doi.org/`, for example `10.59350/x5a0t-dh905`. Run everything from the blog root, `~/i/R/blog/q`.

**The simplest way to handle it** is to keep the DOI and finish the post soon (a few days). The DOI cannot be deleted anyway, and one email to Martin is easier than asking him to remove the record and then add it back. If you decide the post must not be public, see Step 8.

### Step 1: Confirm what happened

```
grep -c '^<slug>' dois.tsv
curl -s https://www.fharrell.com/index.xml | grep -c 'post/<slug>/'
```

The first number should be `0` (the DOI is not one of yours). The second should be above `0` (the draft is in the live feed).

### Step 2: Make sure the draft guard is installed (one time only)

```
grep -c 'is_draft' set-doi-guid.R
```

If this prints `1` or more, the guard is in `set-doi-guid.R`. If it prints `0`, add the guard block (file `draft-guard-block.R`) to `set-doi-guid.R`, on a new line directly above the comment that begins `# Remove the "How to cite this article" box`. With the guard, drafts and posts without a DOI are removed from the feed on every render.

### Step 3: Take the draft out of the feed (but not off the site)

Render the whole site, not just the post, then check that the draft is no longer in the feed:

```
quarto render
grep -c 'post/<slug>/' _site/index.xml
```

The check should print `0`. This removes only the **feed item**, so Rogue Scholar and feed readers stop seeing the draft. The draft's **page** is still rendered into `_site`, so "deploy as usual" puts it on the site again, and that is what you want: the DOI already points to that page, and removing it would show a 404 to anyone who clicks the DOI. The page is not linked from anywhere on the blog, so only people who know the address will find it. (If the post must not be public at all, see Step 8.)

Now deploy as usual.

### Step 4: Write to Martin (now)

Send this to martin@front-matter.de:

> **Subject:** Draft post harvested by mistake: <doi>
>
> Hi Martin, an unfinished draft of mine was in my feed by mistake, and Rogue Scholar registered it: https://doi.org/<doi> (https://www.fharrell.com/post/<slug>/). I have now removed it from the feed. I will finish and publish the post within about <number> days and I want to keep this DOI for it.
>
> Please (1) leave the DOI in place, (2) do not promote or circulate the draft record in the meantime, and (3) when I tell you the post is final, re-harvest it and replace the archived copy, title, abstract and authors.
>
> One question: when I publish, the feed item will have the DOI URL as its guid (as for my other posts), while you first harvested it with the post URL as the guid. Will it attach to the existing record, or does it need your help to avoid a duplicate? Thanks, Frank

### Step 5: Wait, and do not make another DOI

While you finish the post, do not run `make-dois.R` for this slug. It would create a second DOI for the same post. Keep `draft: true` until the post is ready.

### Step 6: When the post is finished and ready to publish

1. Change `draft: true` to `draft: false` in `post/<slug>/index.qmd`.
2. Add the existing DOI to the master list. First a dry run, then for real:
   ```
   Rscript adopt-doi.R <slug> <doi>
   Rscript adopt-doi.R <slug> <doi> --write
   ```
3. Put the DOI into the post's own metadata file:
   ```
   Rscript sync-doi-metadata.R
   Rscript sync-doi-metadata.R --write
   ```
4. Render the whole site: `quarto render`. Check that the summary line from `set-doi-guid.R` ends without errors, and that the feed now carries the DOI as the guid: `grep -c '<guid>https://doi.org/<doi>' _site/index.xml` should print `1`. (<guid> is literal)
5. Back up the list of DOIs: `./doi-backup`
6. Commit and push: `git add dois.tsv post/<slug> && git commit -m "add DOI for <slug>" && gpush`
7. Deploy as usual, then check the live site: `zsh check-live.sh`. It should end with `ALL OK`.

### Step 7: Write to Martin again (after it is published)

> **Subject:** <slug> is now final: please re-archive
>
> Hi Martin, https://www.fharrell.com/post/<slug>/ is now final and published, and the feed item has https://doi.org/<doi> as its guid. Please re-harvest it, replace the archived copy, and refresh the title, abstract and authors in the record for this DOI (and make sure no duplicate record was created). Thanks, Frank

Afterwards, open https://doi.org/<doi> and check that it shows the final text.

### Step 8: If the post must not be public after all

Do Steps 1 to 3 (guard, render, deploy), and also remove the post's page from the deployed site. Then write to Martin: say that the post was harvested by mistake and is not to be published, give the DOI and the address, and ask him to withdraw the record and the archived copy. The DOI itself cannot be deleted. Never reuse that DOI for another post. Keep the slug as a draft and, if you later publish under it, use Step 6 with this same DOI.

### Notes

- **ORCID.** The DOI also appears on your ORCID record, because Rogue Scholar or Crossref reports it there. You can remove the work from ORCID, but it may come back while the DOI exists. It will point to the final article once the post is published.
- **Previewing drafts.** After the draft guard is installed, you can render a draft (the single file or the whole site) and view it in `_site`; it will not enter the feed. Before any deploy, `grep -c 'post/<slug>/' _site/index.xml` should print `0` for a draft.
