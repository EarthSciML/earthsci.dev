# earthsci.dev design

One Hugo site (`earthsci.dev`) holds the documentation of six repos. This repo
also owns the shared API-doc tooling, which the other repos run from here
instead of carrying copies.

| id | repo | notes |
|---|---|---|
| `ast` | EarthSciML/EarthSciAST | julia, typescript, python, rust, go bindings; narrative pages |
| `io` | EarthSciML/EarthSciIO | python, julia, rust |
| `astdiff` | EarthSciML/EarthSciASTDiff | julia, python, rust |
| `integrator` | EarthSciML/EarthSciIntegrator | julia, rust |
| `discretizations` | EarthSciML/EarthSciDiscretizations | generated catalog, no API ref |
| `models` | EarthSciML/EarthSciModels | generated catalog, no API ref |

Site URLs: `earthsci.dev/` (intro, quick start), `earthsci.dev/<id>/...`.

## Data flow

```
source repo (push to main)
  docs.yml (small caller workflow)
    on push to main (version `dev`) and on push of a tag vX.Y.Z (that version)
    job extract (matrix: bindings)   uses EarthSciML/earthsci.dev/.github/actions/api-extract@main
    job bundle                       project prebuild steps, then
                                     uses EarthSciML/earthsci.dev/.github/actions/docs-bundle@main
        render API ref -> docs/content/generated/api/
        render literate Lean chapters (docs/lean/config.toml) -> docs/content/generated/<chapter>/
        assemble the version's bundle (site.toml + content/ + static/)
        merge bundle into orphan branch `docs-bundle` of the SOURCE repo
          (one directory per version; tools/publish.py)
        repository_dispatch(event_type=docs-updated, payload {id, repo, sha, version}) -> EarthSciML/earthsci.dev
earthsci.dev (.github/workflows/site.yml, on repository_dispatch / push / manual)
  tools/assemble.py: for every project in projects.toml, fetch `docs-bundle`
  branch of its repo, copy the latest version into content/<id>/ and static/<id>/ and every
  version into <id>/<version>/ (see Versions), rewrite root-relative links to
  /<id>/..., write data/projects/<id>.json
  hugo build, link check, deploy to GitHub Pages (CNAME earthsci.dev)
```

Every build refetches every project's latest `docs-bundle`, so the result is
the same whichever repo triggered it; the dispatch payload only names what
changed (for the run summary). A repo with no `docs-bundle` branch yet is
skipped with a warning. On pull requests the source repo's workflow runs
extract + render strictly and builds the bundle but does not push or dispatch.

Secrets: each source repo needs `DOCS_APP_ID` and `DOCS_APP_PRIVATE_KEY` (a
GitHub App installed on EarthSciML/earthsci.dev with contents:write; org-level
secrets work). The bundle job mints a short-lived token from them with
`actions/create-github-app-token` and passes it to `docs-bundle` as
`dispatch-token`. Pushing `docs-bundle` uses the repo's own `GITHUB_TOKEN` (needs
`contents: write` in the bundle job).

## Versions

A project's docs are versioned as a whole: content, static assets, the generated
API reference, narrative pages and catalogs. Versions are `dev` (main) and one
`vX.Y.Z` per release tag (`vX.Y.Z-pre` tags are versions too, but never
`latest`).

```
/<id>/           latest: the newest non-prerelease tag (dev while there is none)
/<id>/dev/       main
/<id>/v1.2.0/    a release
```

- **Bundle.** `tools/bundle.py --version <v>` builds ONE version's complete tree:
  `bundle.json`, `content/` (including `generated/`, the API reference
  among it) and `static/`. A tag bundle is built from the code, docs config and
  prebuild steps at that tag, so a tag build runs everything a main build does.
- **`docs-bundle` branch.** One directory per version (`dev/`, `v1.2.0/`, ...,
  each a bundle tree) plus `versions.json` (`{"latest", "versions"}`). The set of
  versions is just those directories, so there is no separate state.
  `tools/publish.py` clones the branch, replaces the published version's
  directory, prunes, and pushes the result as a single orphan commit (history does
  not grow; `--force-with-lease`, retried after a conflicting concurrent
  publish). A branch in the first layout (one flat `dev` tree plus
  `api/<version>/` trees) is migrated to `dev/` on the next publish and assembled
  as `dev` meanwhile; API-only tag trees from that layout are dropped, and the
  next tag build recreates them whole.
- **Source repo.** `docs.yml` runs on pushes to main and on tags `v*`, in every
  repo. The `docs-bundle` action derives the version from the ref (override with
  its `version` input). Tags that are not `vX.Y.Z[-pre]` are ignored with a
  notice. Pull requests only validate.
- **Bounded size.** Only the newest patch of each of the newest N minor series
  is kept (plus `dev`, and the newest prerelease if it is newer than `latest`).
  N is `max-minor-versions` on the action (default 5) on the branch, and
  `max_minor_versions` in `projects.toml` (default 5, per-project override) on
  the site. 0 keeps everything. Every kept version is a full copy of the project
  in the built site, so keep N modest for projects with large catalogs or plots.
- **Site.** `tools/assemble.py` copies the `latest` tree to `content/<id>/` and
  `static/<id>/` and each kept version to `content/<id>/<version>/` and
  `static/<id>/<version>/`. Links inside a version tree (`/guide/...`,
  `/generated/api/...`, static assets) are rewritten to stay in that version
  (`/<id>/<version>/...`); the `latest` copy keeps `/<id>/...`. Global prefixes
  (taxonomies, pagefind) are never prefixed. `data/projects/<id>.json` holds
  `versions = {latest, latest_is_release, list}`, the latest tree's `nav`, and
  `nav_by_version` (each version's own `site.toml` nav).
- **Taxonomies.** Hugo taxonomies are site-wide, so only the `latest` copy
  contributes: versioned copies lose the front matter keys of every configured
  taxonomy (singular and plural, from `hugo.toml`) and `url`/`aliases` (which
  would collide with latest's pages). Only YAML and TOML front matter is
  handled.
- **UI.** `layouts/partials/version.html` (included by `baseof.html` on every
  page of a project) shows a version dropdown (`latest (v1.2.0)`, `dev`, each
  version) and a banner on `dev`, older and pre-release versions linking to the
  latest release. A little JS retargets each dropdown link to the same page in
  that version when it exists, otherwise it goes to that version's root. The
  project header's nav is the viewed version's. Only the `latest` copy is indexed
  by Pagefind; the other versions' pages carry `noindex` and are excluded from
  search.
- **No release yet.** The project has `dev` only; `latest` is `dev` and the
  dropdown lists just `dev`.
- **Caveat.** Per-symbol source links in generated pages point at the commit that
  built that version, but the `[spec]` links render.py writes (`blob/main/...`)
  point at main in every version.

## Source-repo docs contract

A source repo keeps only content and configuration; no `hugo.toml`, no layouts,
no extraction scripts.

### `docs/site.toml` (required)

```toml
id = "io"                           # URL slug; must match projects.toml here
title = "EarthSciIO"
description = "One-sentence summary shown on the home page and section index."
repo = "EarthSciML/EarthSciIO"
content = "docs/content"            # default; Hugo markdown, `_index.md` is the section landing page
static = "docs/static"              # default; optional; copied to /<id>/...
prebuild = ["python3 docs/generate_catalog.py"]   # optional; informational here, the
                                    # caller workflow runs them before docs-bundle
[[nav]]                             # optional; project header links. paths are relative to /<id>/
title = "Operators"
path = "operators/"
```

The API reference link (`generated/api/`) is added to the nav automatically
when `docs/api/config.toml` exists. Content links that are root-relative
(`/generated/api/ref/x`, `/plots/a.png`) are written as if the project were the
site root; assemble prefixes `/<id>`. Hugo `title`/`weight` front matter works
as usual. Generated content (`docs/content/generated/`) is never committed.

### `docs/api/config.toml` (only for projects with an API reference)

```toml
manifest = "api-surface.json"       # default; canonical-operation manifest (see tools/api_docs/README.md)
examples = "docs/api/examples"      # default
groups   = "docs/api/groups.toml"   # default
guides   = "docs/api/guides"        # default

[reference]                         # prose for the generated landing pages
summary = "..."                     # the project's one-paragraph description of its bindings

[bindings.python]                   # binding names: julia typescript python rust go
path = "pkg/earthsci-ast-py"        # package root, relative to the repo root
package = "earthsci_ast"            # importable/crate/module name (per-binding extras documented in tools/api_docs/README.md)
```

The extractors, the example runner scripts, `regions.py` and `render.py` take
`--repo-root` and read this file; nothing project-specific is hard-coded in
`tools/api_docs/`. Build output goes under `<repo>/build/` (gitignored).

### `docs/lean/config.toml` (only for projects with literate Lean chapters)

```toml
root = "formal"                     # the Lean package
[[chapter]]
title = "Document formats"
out = "docs/content/generated/document-formats"
modules = ["Esm.Document.Notation", "Esm.Document.**"]
```

A chapter is a specification written as commented Lean source, published as
one page per module. The `docs-bundle` action runs
`tools/api_docs/extract_lean.py` before bundling; it reads source text only (no
Lean build). The pages land under `generated/` like every other generated
content, are versioned with the rest of the project's docs, and appear in the
header through an ordinary `[[nav]]` entry. Schema and page format:
`tools/api_docs/README.md`, §6.

### `api-surface.json`

The manifest format is the one EarthSciAST already uses (`symbols` with
`name`, `kind`, `tier`, `bindings`; plus `capability_profiles`,
`binding_profiles`). New repos may omit `capability_profiles`/`binding_profiles`
(then every binding is in one `core` profile) and may mark everything `stable`.

## This repo

```
hugo.toml, layouts/, static/css/   the shared site theme (no external theme)
content/_index.md, content/quickstart/ ...   intro and quick start (owned here)
projects.toml                      [[project]] id, repo, title, order
tools/api_docs/                    generalized API-doc tooling + README (and extract_lean.py)
tools/assemble.py                  bundle fetch/copy/link-rewrite (+ tests)
tools/bundle.py                    builds a bundle from a source repo (used by docs-bundle)
tools/publish.py, tools/versions.py  merge a bundle into the docs-bundle branch; version ordering/pruning
.github/actions/api-extract        composite action: one binding's extract + examples
.github/actions/docs-bundle        composite action: render + bundle + push + dispatch
.github/workflows/site.yml         build and deploy
templates/docs.yml                 the caller workflow a source repo installs
```

## Cross-project links

`assemble.py` prefixes every root-relative link with `/<id>`, so a link from one
project to another must be an absolute URL (`https://earthsci.dev/ast/...`).

## Home page demo

The home page opens on a live example model: the hero is an animation of its
simulation, and below it the model document is shown as Typst, Markdown and
`.esm` JSON (all three editable) next to its rendering (the Typst tab as
Typst pages, the Markdown and `.esm` tabs as HTML).

```
examples/<id>.typ, <id>.md   the seven examples: self-contained (grid and
                             discretization rules in the document), the
                             same narrative in both markups
data/demo.toml               order, which unknown to animate, colour map,
                             time span, solver algorithm, legend text
tools/demo_build.mjs         site build step (after assemble, before hugo)
static/demo/<id>/            its output (not committed), per domain shape:
                             <shape>.typ/.md/.esm, <shape>.png (frames),
                             <shape>-page-N.svg; and meta.json
static/js/demo/              the page script
```

`demo_build.mjs` loads EarthSciAST's wasm build from the assembled
EarthSciAST bundle (`static/ast/wasm/`) under Node. For each example it checks
that the `.typ` and `.md` parse to the same `.esm`, validates it, solves it
at each domain shape in `demo.toml` `shapes` (NX:NY of 2:1, 3:2, 1:1 and 2:3,
each with about the document's default cell count and its cell size; 1-D
examples only at their own grid), writing for each shape the document at that grid size (the
authored Typst and Markdown with only the NX/NY defaults changed, each
checked by parsing it back), the animated unknown's frames as an 8-bit PNG
atlas, and the
Typst pages rendered with the `typst` CLI against the `esm` package the same bundle
ships (`static/ast/typst/`). A broken example fails the site build; a bundle
without the wasm build skips the demo with a warning.

The page needs no wasm until a reader edits: everything it first shows is
those static files. It shows the shape closest to the hero's aspect ratio
(filling it) — the document in the editor is that shape's copy, so the text
and the animation agree — and switches on resize while unedited. The first edit starts the wasm build in two Web Workers
(one re-reads the document and prints the other forms; one re-solves, and is
restarted to cancel a stale run). A re-solve runs the document as edited; if
the reader changed NX/NY, the domain is drawn whole, centred, at its own
aspect ratio; and the Typst tab of an edited document is
compiled with typst.ts, which fetches the `esm` package tarball from
`/ast/typst/`. The narrative prose is not part of the `.esm`, so a form
regenerated from an edit of the other one has none.
