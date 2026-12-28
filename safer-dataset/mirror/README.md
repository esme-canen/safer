# Mirrored sources

Copies of the dataset's web-only sources: those with no DOI, PMID or PMCID, such as agency web
pages, reports and news items. Web pages change or disappear, so the copy cited is kept here, in
git. Sources with an identifier can always be retrieved again and are kept in the gitignored
`cache/` instead.

Each file is `<source_id>.<html|pdf|xml|xlsx>`, as fetched or saved by hand; `data/source_links.csv`
records where it came from (`fulltext_url`, `alt_urls`) and when (`checked`). Some came from the
Internet Archive because the live page had gone. `scripts/fetch_sources.py` writes and reads this
folder; its extracted text goes to `cache/fulltext/<source_id>.txt`.

To add one by hand, save the page (or a PDF print of it) as `mirror/<source_id>.html` (or `.pdf`)
and run `python scripts/fetch_sources.py fetch --only <source_id>`.
