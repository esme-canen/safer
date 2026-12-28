"""Find and cache full texts of the dataset's sources.

    python scripts/fetch_sources.py                 # resolve new sources, then fetch anything not cached
    python scripts/fetch_sources.py resolve         # identifiers and open full-text links -> data/source_links.csv
    python scripts/fetch_sources.py fetch           # download full texts into cache/fulltext/ and extract text
    python scripts/fetch_sources.py status          # what is cached, what is missing
    python scripts/fetch_sources.py path ID [ID ..] # print the cached text file for each source
    python scripts/fetch_sources.py missing         # sources with no copy yet, and where to save one -> cache/missing_fulltext.csv
    options: --only ID,ID   --refresh (redo rows that are done)   --retry (redo rows with no full text yet)

`data/source_links.csv` is committed: per source, its DOI, PMID, PMCID, an open full-text URL and
how it was found. `build_dataset.py` merges those columns into `data/sources.csv`. Hand edits to
source_links.csv are kept: `resolve` skips rows that are already there unless --refresh (or
--retry for rows without a full-text link), so to point a source at a different copy, edit its
`fulltext_url` and run `fetch --only ID --refresh`.

Where the copies go depends on whether the source can be found again:
- A source with a DOI, PMID or PMCID can always be retrieved again, so its copy is kept in the
  gitignored cache, `cache/fulltext/<source_id>.<pdf|xml|html|xlsx|docx>`.
- A source with none of these (a web page, an agency report, a news item) may change or vanish, so
  its copy is mirrored in `mirror/<source_id>.<ext>`, which is committed. `fetch` moves a cached
  copy into the mirror when it finds one there.
Extracted text always goes to `cache/fulltext/<source_id>.txt`. A paper with no open copy can be
added by hand: put a copy at `cache/fulltext/<source_id>.pdf` (or .html / .xml; a web-only source
at `mirror/<source_id>.<ext>`) and run `fetch --only ID` to extract its text.

Only open routes are used: PubMed Central (NCBI E-utilities and Europe PMC), open-access locations
listed by OpenAlex (and by Unpaywall if UNPAYWALL_EMAIL is set), and the source's own URL for
reports and web pages. OPENALEX_API_KEY is used if set; without it OpenAlex shares a small daily
budget per IP address, so it is only asked about DOIs that PMC does not cover.
"""

from __future__ import annotations

import csv
import datetime as dt
import html
import html.parser
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree
import zipfile
from difflib import SequenceMatcher
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCES = ROOT / "data" / "sources.csv"
LINKS = ROOT / "data" / "source_links.csv"
CACHE = ROOT / "cache" / "fulltext"
MIRROR = ROOT / "mirror"
COLUMNS = ["source_id", "doi", "pmid", "pmcid", "fulltext_url", "fulltext_kind", "status", "checked", "note", "alt_urls"]
# status: open (an open full text was found), web (a report or web page: the source's own URL is the
# text), none (no open copy found: add one by hand), no_url (nothing to fetch), manual (set by hand)
# Python's own user agent: honest about what is asking, and accepted by sites (cdc.gov) that refuse
# unfamiliar agent strings. NCBI requests also name the tool (tool=safer-dataset).
UA = f"Python-urllib/{sys.version_info.major}.{sys.version_info.minor}"
NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
_last_call: dict[str, float] = {}


# ---------------------------------------------------------------- http
def get(url: str, params: dict | None = None, accept: str = "*/*", tries: int = 3) -> tuple[bytes, str]:
    """GET with a per-host pause (NCBI allows 3 requests a second without a key) and retries on
    429 / 5xx. Returns (body, content type)."""
    if params:
        url += ("&" if "?" in url else "?") + urllib.parse.urlencode(params)
    host = urllib.parse.urlparse(url).netloc
    for attempt in range(tries):
        wait = 0.4 - (time.time() - _last_call.get(host, 0))
        if wait > 0:
            time.sleep(wait)
        _last_call[host] = time.time()
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": accept})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read(), r.headers.get("Content-Type", "")
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504) and attempt < tries - 1:
                time.sleep(2 * (attempt + 1))
                continue
            raise
        except (urllib.error.URLError, TimeoutError):
            if attempt < tries - 1:
                time.sleep(2 * (attempt + 1))
                continue
            raise
    raise RuntimeError("unreachable")


def get_json(url: str, params: dict | None = None):
    body, _ = get(url, params, accept="application/json")
    return json.loads(body)


# ---------------------------------------------------------------- identifiers
DOI_RE = re.compile(r"\b(10\.\d{4,9}/[^\s\"<>|]+)", re.I)


def clean_doi(d: str) -> str:
    return d.rstrip(".,;)").lower()


def ids_from_text(url: str, citation: str) -> dict:
    out = {}
    m = DOI_RE.search(url) or DOI_RE.search(citation)
    if m:
        out["doi"] = clean_doi(m.group(1))
    m = re.search(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)", url) or re.search(r"\bPMID:?\s*(\d+)", citation)
    if m:
        out["pmid"] = m.group(1)
    m = re.search(r"\b(PMC\d+)", url) or re.search(r"/pmc/articles/(\d+)", url) or re.search(r"\b(PMC\d+)", citation)
    if m:
        out["pmcid"] = m.group(1) if m.group(1).startswith("PMC") else "PMC" + m.group(1)
    return out


def pubmed_summary(pmid: str) -> dict:
    d = get_json(NCBI + "esummary.fcgi", {"db": "pubmed", "id": pmid, "retmode": "json", "tool": "safer-dataset"})
    rec = d.get("result", {}).get(pmid, {})
    out = {"title": rec.get("title", "")}
    for a in rec.get("articleids", []):
        if a.get("idtype") == "doi":
            out["doi"] = clean_doi(a["value"])
        if a.get("idtype") == "pmc":
            out["pmcid"] = a["value"]
    return out


def pmid_for_doi(doi: str) -> str | None:
    d = get_json(NCBI + "esearch.fcgi", {"db": "pubmed", "term": f"{doi}[aid]", "retmode": "json", "tool": "safer-dataset"})
    ids = d.get("esearchresult", {}).get("idlist", [])
    return ids[0] if len(ids) == 1 else None


def ids_for_pmcid(pmcid: str) -> dict:
    d = get_json("https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/",
                 {"ids": pmcid, "format": "json", "tool": "safer-dataset"})
    rec = (d.get("records") or [{}])[0]
    return {k: (clean_doi(v) if k == "doi" else str(v)) for k, v in rec.items() if k in ("doi", "pmid") and v}


def _norm(s: str) -> str:
    return re.sub(r"[^a-z0-9 ]+", " ", s.lower()).strip()


def looks_scholarly(citation: str) -> bool:
    """A journal article citation: 'et al.' or 'Journal Year;Volume'."""
    return bool(re.search(r"\bet al\b", citation) or re.search(r"\b(19|20)\d\d\s*;\s*\d+", citation))


def crossref_doi(citation: str) -> tuple[str | None, str]:
    """Match a citation string to a DOI. Accept only if the matched title's words nearly all occur
    in the citation (Crossref always returns something)."""
    query = re.sub(r"https?://\S+", "", citation)[:400]
    d = get_json("https://api.crossref.org/works", {"query.bibliographic": query, "rows": 3, "select": "DOI,title"})
    cite_words = set(_norm(citation).split())
    for item in d.get("message", {}).get("items", []):
        title = (item.get("title") or [""])[0]
        words = _norm(title).split()
        if len(words) < 4:
            continue
        found = sum(w in cite_words for w in words) / len(words)
        if found >= 0.85:
            return clean_doi(item["DOI"]), title
    return None, ""


# ---------------------------------------------------------------- open full-text locations
def openalex_oa(doi: str) -> list[tuple[str, str]]:
    """Every open copy OpenAlex lists for a DOI, PDFs first (publisher, repository, preprint)."""
    params = {"select": "open_access,best_oa_location,locations"}
    if os.environ.get("OPENALEX_API_KEY"):
        params["api_key"] = os.environ["OPENALEX_API_KEY"]
    try:
        d = get_json(f"https://api.openalex.org/works/doi:{doi}", params)
    except urllib.error.HTTPError:
        return []
    locs = [loc for loc in [d.get("best_oa_location")] + (d.get("locations") or []) if loc and loc.get("is_oa")]
    pdfs = [(loc["pdf_url"], "pdf") for loc in locs if loc.get("pdf_url")]
    pages = [(loc["landing_page_url"], "html") for loc in locs if loc.get("landing_page_url")]
    oa = (d.get("open_access") or {}).get("oa_url")
    out, seen = [], set()
    for u, kind in pdfs + ([(oa, "html")] if oa else []) + pages:
        if scriptable(u) and u not in seen and "doi.org/" not in u:
            seen.add(u)
            out.append((u, kind))
    return out


def unpaywall_oa(doi: str) -> list[tuple[str, str]]:
    email = os.environ.get("UNPAYWALL_EMAIL")
    if not email:
        return []
    try:
        d = get_json(f"https://api.unpaywall.org/v2/{doi}", {"email": email})
    except urllib.error.HTTPError:
        return []
    out = []
    for loc in d.get("oa_locations") or []:
        for u, kind in ((loc.get("url_for_pdf"), "pdf"), (loc.get("url"), "html")):
            if u and scriptable(u) and u not in [x for x, _ in out]:
                out.append((u, kind))
    return out


def pmc_fulltext_url(pmcid: str) -> str | None:
    """PMC's JATS XML, if PMC lets scripts have the full text: NCBI efetch, then Europe PMC (which
    serves some articles efetch does not). The PMC website itself blocks scripts."""
    for url in (NCBI + "efetch.fcgi?" + urllib.parse.urlencode({"db": "pmc", "id": pmcid[3:], "tool": "safer-dataset"}),
                EPMC + f"{pmcid}/fullTextXML"):
        try:
            body, _ = get(url)
        except (urllib.error.URLError, TimeoutError):
            continue
        if b"<body" in body:
            return url
    return None


def scriptable(url: str) -> bool:
    """PMC's article pages block scripts; a link there is no use to `fetch`."""
    host = urllib.parse.urlparse(url).hostname or ""
    return not (re.search(r"(pmc\.ncbi\.nlm\.nih\.gov|ncbi\.nlm\.nih\.gov/pmc)/", url) or host in ("localhost", "127.0.0.1"))


def resolve(row: dict) -> dict:
    sid, url, citation = row["source_id"], row["url"], row["citation"]
    out = {"source_id": sid, "checked": dt.date.today().isoformat()}
    ids = ids_from_text(url, citation)
    if not ids and not url:
        if not looks_scholarly(citation):
            return {**out, "status": "no_url", "note": "no URL and not a journal citation"}
    if not ids and looks_scholarly(citation):
        doi, title = crossref_doi(citation)
        if doi:
            ids["doi"], out["note"] = doi, f"DOI matched by Crossref: {title[:120]}"
    try:
        if ids.get("pmcid") and not (ids.get("pmid") and ids.get("doi")):
            ids = {**ids_for_pmcid(ids["pmcid"]), **ids}
        if ids.get("doi") and not ids.get("pmid"):
            p = pmid_for_doi(ids["doi"])
            if p:
                ids["pmid"] = p
        if ids.get("pmid") and not (ids.get("doi") and ids.get("pmcid")):
            s = pubmed_summary(ids["pmid"])
            ids = {**{k: v for k, v in s.items() if k in ("doi", "pmcid")}, **ids}
    except (urllib.error.URLError, json.JSONDecodeError) as e:
        out["note"] = (out.get("note", "") + f"; identifier lookup failed: {e}").lstrip("; ")
    out.update({k: ids[k] for k in ("doi", "pmid", "pmcid") if ids.get(k)})

    if not (ids.get("doi") or ids.get("pmid") or ids.get("pmcid")):
        if url:
            return {**out, "fulltext_url": url, "fulltext_kind": "", "status": "web"}
        return {**out, "status": "none", "note": (out.get("note", "") + "; journal citation without an identifier or URL").lstrip("; ")}

    if ids.get("pmcid"):
        u = pmc_fulltext_url(ids["pmcid"])
        if u:
            return {**out, "fulltext_url": u, "fulltext_kind": "xml", "status": "open"}
    if ids.get("doi"):
        found = unpaywall_oa(ids["doi"]) or openalex_oa(ids["doi"])
        if found:
            (u, kind), rest = found[0], found[1:]
            return {**out, "fulltext_url": u, "fulltext_kind": kind, "status": "open", "alt_urls": " ".join(x for x, _ in rest)}
    if url and scriptable(url) and not re.search(r"doi\.org|pubmed", url):
        return {**out, "fulltext_url": url, "fulltext_kind": "", "status": "web",
                "note": (out.get("note", "") + "; no open copy of the article; the source URL is used").lstrip("; ")}
    why = ("PMC has it, but not to scripts (retry with --retry when Europe PMC is up, or save it by hand)" if ids.get("pmcid")
           else "no open copy found: add one to the cache by hand")
    return {**out, "status": "none", "note": (out.get("note", "") + "; " + why).lstrip("; ")}


# ---------------------------------------------------------------- text extraction
class _Text(html.parser.HTMLParser):
    SKIP = {"script", "style", "noscript", "nav", "header", "footer", "svg"}
    BLOCK = {"p", "div", "br", "li", "tr", "h1", "h2", "h3", "h4", "h5", "h6", "title", "sec", "table", "caption"}

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.parts, self.skip = [], 0

    def handle_starttag(self, tag, attrs):
        if tag in self.SKIP:
            self.skip += 1
        elif tag in self.BLOCK:
            self.parts.append("\n")

    def handle_endtag(self, tag):
        if tag in self.SKIP and self.skip:
            self.skip -= 1
        elif tag in self.BLOCK:
            self.parts.append("\n")

    def handle_data(self, data):
        if not self.skip:
            self.parts.append(data)


def markup_text(data: bytes) -> str:
    p = _Text()
    p.feed(data.decode("utf-8", errors="replace"))
    text = html.unescape("".join(p.parts))
    text = re.sub(r"[ \t\r\f\v]+", " ", text)
    return re.sub(r"\n\s*\n+", "\n\n", text).strip()


def pdf_text(path: Path) -> str | None:
    try:
        from pypdf import PdfReader
    except ImportError:
        print("  (pypdf not installed: pip install pypdf to extract PDF text)")
        return None
    reader = PdfReader(str(path))
    return "\n\n".join(f"[page {i + 1}]\n" + (page.extract_text() or "") for i, page in enumerate(reader.pages))


def xlsx_text(path: Path) -> str:
    """The cells of a workbook, a line for each row, with the name of each sheet above it."""
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(path) as z:
        part = lambda name: xml.etree.ElementTree.fromstring(z.read(name))
        words = lambda x: "".join(t.text or "" for t in x.iter(ns + "t"))
        shared = [words(x) for x in part("xl/sharedStrings.xml")] if "xl/sharedStrings.xml" in z.namelist() else []
        target = {r.get("Id"): r.get("Target") for r in part("xl/_rels/workbook.xml.rels")}
        out = []
        for sheet in part("xl/workbook.xml").iter(ns + "sheet"):
            where = target[sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")]
            out.append(f"\n[sheet {sheet.get('name')}]")
            for row in part(where.lstrip("/") if where.startswith("/") else f"xl/{where}").iter(ns + "row"):
                cells = []
                for c in row.iter(ns + "c"):
                    v = c.find(ns + "v")
                    if v is not None and v.text is not None:
                        cells.append(shared[int(v.text)] if c.get("t") == "s" else v.text)
                    elif c.get("t") == "inlineStr":
                        cells.append(words(c))
                if cells:
                    out.append(" | ".join(cells))
    return "\n".join(out).replace("\xa0", " ").strip()


def docx_text(path: Path) -> str:
    """The text of a Word document: a line for each paragraph, and for each row of a table with its cells between bars."""
    ns = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    words = lambda x: "".join(t.text or "" for t in x.iter(ns + "t"))
    with zipfile.ZipFile(path) as z:
        body = xml.etree.ElementTree.fromstring(z.read("word/document.xml")).find(ns + "body")
    out = []
    for part in body:
        if part.tag == ns + "tbl":
            out += [" | ".join(words(c) for c in row.iter(ns + "tc")) for row in part.iter(ns + "tr")] + [""]
        elif words(part).strip():
            out.append(words(part))
    return "\n".join(out).strip()


def kind_of(body: bytes, content_type: str) -> str:
    if body[:4] == b"PK\x03\x04" and b"word/document.xml" in body:
        return "docx"
    if body[:4] == b"PK\x03\x04" and "spreadsheetml" in content_type:      # before the test for "xml" in the type
        return "xlsx"
    if body[:5] == b"%PDF-":
        return "pdf"
    head = body[:2000].lstrip().lower()
    if b"<html" in head or b"<!doctype html" in head or "html" in content_type:
        return "html"
    if head.startswith(b"<?xml") or b"<pmc-articleset" in head or b"<article" in head or "xml" in content_type:
        return "xml"
    return "txt"


def blocked(body: bytes) -> bool:
    """A bot check or error page instead of the document."""
    low = body[:20000].lower()
    return len(body) < 30000 and any(s in low for s in (b"captcha", b"checking your browser", b"access denied", b"enable javascript"))


def landing_pdf(body: bytes) -> str | None:
    """An article landing page (abstract, links) rather than the article: returns the PDF link it
    advertises ('' if none). None means the page looks like a full text."""
    m = re.search(rb'<meta[^>]+name="citation_pdf_url"[^>]+content="([^"]+)"', body[:200000], re.I)
    if m is None and b'name="citation_title"' not in body[:200000] and b'name="dc.title"' not in body[:200000].lower():
        return None
    if len(markup_text(body)) > 30000:        # long enough to be the article itself
        return None
    if m:
        return m.group(1).decode()
    any_pdf = re.search(rb'href="([^"]+\.pdf)"', body[:500000], re.I)   # repository pages (EPrints, DSpace)
    return any_pdf.group(1).decode() if any_pdf else ""


def web_only(link: dict) -> bool:
    """No DOI, PMID or PMCID: nothing to retrieve the source by later, so its copy is mirrored."""
    return not (link.get("doi") or link.get("pmid") or link.get("pmcid"))


def cached(sid: str) -> Path | None:
    for d in (MIRROR, CACHE):
        for ext in ("pdf", "xml", "html", "xlsx", "docx"):
            p = d / f"{sid}.{ext}"
            if p.exists():
                return p
    return None


def text_path(sid: str) -> Path:
    return CACHE / f"{sid}.txt"


def extract(path: Path) -> Path | None:
    text = {".pdf": pdf_text, ".xlsx": xlsx_text, ".docx": docx_text}.get(path.suffix, lambda p: markup_text(p.read_bytes()))(path)
    if text is None:
        return None
    out = text_path(path.stem)
    out.write_text(text)
    return out


def place(link: dict) -> str | None:
    """Move a copy to where it belongs (mirror for web-only sources, cache otherwise)."""
    have = cached(link["source_id"])
    if have is None:
        return None
    home = MIRROR if web_only(link) else CACHE
    if have.parent == home:
        return None
    home.mkdir(parents=True, exist_ok=True)
    have.rename(home / have.name)
    return f"moved to {home.relative_to(ROOT)}/"


def fetch(link: dict, refresh: bool) -> str:
    sid = link["source_id"]
    moved = place(link)
    have = cached(sid)
    if have and not refresh:
        if not text_path(sid).exists():
            extract(have)
            return "text extracted" + (f"; {moved}" if moved else "")
        return moved or "cached"
    if not link.get("fulltext_url"):
        return "nothing to fetch"
    errors, body = [], None
    queue = [link["fulltext_url"]] + (link.get("alt_urls") or "").split()
    tried = set()
    while queue:
        url = queue.pop(0)
        if url in tried:
            continue
        tried.add(url)
        host = urllib.parse.urlparse(url).netloc
        try:
            body, ctype = get(url)
        except (urllib.error.URLError, TimeoutError) as e:
            errors.append(f"{host}: {getattr(e, 'code', '') or e}")
            body = None
            continue
        if blocked(body):
            errors.append(f"{host}: bot check")
            body = None
            continue
        if kind_of(body, ctype) in ("html", "xml") and len(markup_text(body)) < 2000:
            errors.append(f"{host}: page with no text (a script-built page?)")
            body = None
            continue
        if kind_of(body, ctype) == "html":
            pdf = landing_pdf(body)
            if pdf is not None:                  # an abstract page: try the PDF it links to
                errors.append(f"{host}: landing page only")
                if pdf and scriptable(pdf):
                    queue.insert(0, urllib.parse.urljoin(url, pdf))
                body = None
                continue
        break
    if body is None:
        return "download failed (" + "; ".join(errors) + ")"
    kind = kind_of(body, ctype)
    if kind == "txt":
        kind = "html"
    if have:
        have.unlink()
    home = MIRROR if web_only(link) else CACHE
    home.mkdir(parents=True, exist_ok=True)
    path = home / f"{sid}.{kind}"
    path.write_bytes(body)
    extract(path)
    return f"fetched {kind}, {len(body) // 1024} KB"


# ---------------------------------------------------------------- files
def read_sources() -> list[dict]:
    with open(SOURCES, newline="") as f:
        return list(csv.DictReader(f))


def read_links() -> dict:
    if not LINKS.exists():
        return {}
    with open(LINKS, newline="") as f:
        return {r["source_id"]: r for r in csv.DictReader(f)}


def write_links(links: dict, order: list[str]):
    with open(LINKS, "w", newline="") as f:
        w = csv.DictWriter(f, COLUMNS)
        w.writeheader()
        for sid in order:
            if sid in links:
                w.writerow({c: links[sid].get(c, "") for c in COLUMNS})


def main(argv: list[str]):
    only = next((a.split("=", 1)[1] for a in argv if a.startswith("--only=")), None)
    if "--only" in argv:
        i = argv.index("--only")
        only, argv = argv[i + 1], argv[:i] + argv[i + 2:]
    args = [a for a in argv if not a.startswith("--")]
    cmd = args[0] if args else "all"
    if cmd not in ("all", "resolve", "fetch", "status", "path", "missing"):
        sys.exit(f"unknown command {cmd!r}; see the docstring")
    only = set(only.split(",")) if only else None
    refresh, retry = "--refresh" in argv, "--retry" in argv
    sources = read_sources()
    order = [s["source_id"] for s in sources]
    links = read_links()
    CACHE.mkdir(parents=True, exist_ok=True)

    if cmd == "path":
        for sid in args[1:]:
            t = text_path(sid)
            print(t if t.exists() else f"{sid}: not cached")
        return

    if cmd == "missing":
        cites = {s["source_id"]: s for s in sources}
        rows = []
        for sid in order:
            link = links.get(sid, {})
            if cached(sid) or link.get("status") == "no_url":
                continue                                  # have a copy, or nothing to fetch
            web = web_only(link)
            rows.append({"source_id": sid, "doi": link.get("doi", ""), "pmid": link.get("pmid", ""),
                         "url": f"https://doi.org/{link['doi']}" if link.get("doi") else cites[sid]["url"],
                         "save_as": f"mirror/{sid}.html (or .pdf)" if web else f"cache/fulltext/{sid}.pdf",
                         "citation": cites[sid]["citation"],
                         "why": link.get("note", "") or link.get("status", "unresolved")})
        out = CACHE.parent / "missing_fulltext.csv"
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, ["source_id", "doi", "pmid", "url", "save_as", "citation", "why"])
            w.writeheader()
            w.writerows(rows)
        for r in rows:
            ident = r["doi"] or ("PMID " + r["pmid"] if r["pmid"] else r["url"] or "(no identifier or URL)")
            print(f"{r['source_id']}\t{ident}\t{r['citation'][:110]}")
        print(f"\n{len(rows)} sources without a cached full text; list written to {out.relative_to(ROOT)}")
        return

    if cmd in ("all", "resolve"):
        todo = [s for s in sources if (only is None or s["source_id"] in only)
                and (refresh or s["source_id"] not in links
                     or (retry and links[s["source_id"]].get("status") in ("none", "")))]
        for i, s in enumerate(todo, 1):
            if links.get(s["source_id"], {}).get("status") == "manual" and not refresh:
                continue
            try:
                links[s["source_id"]] = resolve(s)
            except Exception as e:                      # keep going; the row records the failure
                links[s["source_id"]] = {"source_id": s["source_id"], "status": "none", "checked": dt.date.today().isoformat(),
                                         "note": f"resolve failed: {type(e).__name__}: {e}"[:200]}
            r = links[s["source_id"]]
            print(f"[{i}/{len(todo)}] {s['source_id']}: {r.get('status')} {r.get('fulltext_kind', '')} {r.get('note', '')[:80]}")
            write_links(links, order)                   # save as we go
        unknown = set(links) - set(order)
        if unknown:
            print(f"note: source_links.csv has rows for sources no longer in sources.csv: {sorted(unknown)}")

    if cmd in ("all", "fetch"):
        for sid in order:
            if only is not None and sid not in only:
                continue
            link = links.get(sid, {"source_id": sid})
            if not link.get("fulltext_url") and not cached(sid):
                continue
            print(f"{sid}: {fetch(link, refresh)}")
        for p in sorted(MIRROR.glob("*.*")) if MIRROR.exists() else []:
            if p.suffix in (".pdf", ".html", ".xml", ".xlsx") and p.stem not in links:
                print(f"note: {p.relative_to(ROOT)} belongs to no source")

    if cmd in ("all", "status", "fetch", "resolve"):
        have = {sid for sid in order if cached(sid)}
        by_status = {}
        for sid in order:
            by_status.setdefault(links.get(sid, {}).get("status", "unresolved"), []).append(sid)
        mirrored = sum(1 for sid in have if cached(sid).parent == MIRROR)
        print(f"\n{len(have)} of {len(order)} sources have a copy ({mirrored} mirrored in {MIRROR.relative_to(ROOT)}/, "
              f"the rest cached in {CACHE.relative_to(ROOT)}/)")
        for st, ids in sorted(by_status.items()):
            missing = [i for i in ids if i not in have]
            print(f"  {st}: {len(ids)}" + (f"; not cached: {', '.join(missing)}" if missing and st not in ("no_url", "unresolved") else ""))


if __name__ == "__main__":
    main(sys.argv[1:])
