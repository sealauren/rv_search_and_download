# rv_search_and_download

Given a NASA Exoplanet Archive (NEA) export, find and download the radial
velocity (RV) data behind each target star's planet masses.

For every host star in the input table, this pipeline:

1. **Searches VizieR** for an RV table associated with any paper the NEA
   cites for that system (matched by ADS bibcode). A candidate table must
   (a) belong to a journal-published catalog (`J/` class, not VizieR's own
   homogeneous survey catalogs like Gaia), (b) have a title or description
   matching RV keywords, and (c) actually contain an RV column -- verified
   by parsing the catalog's CDS ReadMe byte-by-byte column definitions,
   not just trusting the keyword match alone. Tables that belong to a
   *different* star in a shared multi-target catalog are also filtered
   out -- matched either by hostname text, by HD/HIP number (for catalogs
   that title each per-target table with a bare HD/HIP number instead of
   a common name), or by any other recognized stellar designation the
   title itself names (GJ, LHS, LTT, TOI, KOI, KIC, TIC, Kepler, ... --
   see `vizier_search.DESIGNATION_PREFIXES`) that isn't this host's own,
   even when that other star isn't itself a host in your input catalog.
   A survey-wide table that doesn't name any specific star in its title
   (e.g. "Radial velocities from Keck-HIRES of 63 Kepler planet-hosting
   stars") isn't excluded here -- isolating its rows to one host is stage
   3's job (see below), since there's nothing in the title alone to check.

2. **Falls back to a three-tier ADS/arXiv search** for hosts that have a
   literature Msini mass (proof an RV orbit was fit somewhere) but whose
   provenance reference has no VizieR table:
   - **Tier 1**: the paper's ADS abstract.
   - **Tier 2**: if tier 1 finds nothing and the paper has an arXiv id,
     the full text via [ar5iv.org](https://ar5iv.labs.arxiv.org/) (LaTeXML
     HTML rendering, no PDF parsing needed).
   - **Tier 3**: if tiers 1--2 still find nothing -- including when there's
     no arXiv id, or ar5iv failed to render the paper -- ADS's own
     full-text search index, which is built from the publisher and isn't
     subject to arXiv/LaTeXML rendering failures.

   Each tier looks for named RV instruments/surveys (HARPS, HIRES, etc.),
   and two special-case redirects: a California Legacy Survey mention
   (the data lives in Rosenthal et al. 2021, not the citing paper) and a
   DACE mention or DACE-pipeline spectrograph name (ESPRESSO, HARPS,
   HARPS-N, CORALIE, CARMENES, SOPHIE).

3. **Downloads the resolved data** for every host with a reported Msini
   mass:
   - A direct VizieR table hit from stage 1. If the fetched table
     turns out to combine RV data for several different stars in one
     table (a per-row `Name`/`Star`/`Target`/`Object`/`Source`/`Syst`/
     `System` column with more than one distinct value -- common in
     older survey papers, and in combined-table surveys like Weiss et
     al. 2024's California Kepler Survey, keyed by an internal KOI-style
     system id rather than a star name), it's filtered down to this
     host's rows by matching that column against the host's name,
     HD/HIP designations, and every other alias SIMBAD knows for it
     (KOI, KIC, TIC, ...; see `aliases.get_host_aliases`, cached to
     `cache/simbad_aliases_cache.json`) before saving, rather than
     saving every star's RVs under this one host.
   - Rosenthal et al. 2021's CLS table (J/ApJS/255/8/table6), filtered
     to this host's rows, when a CLS redirect was found in stage 2.
   - A live query to the public DACE archive, by hostname; if that
     returns nothing, retried under every SIMBAD alias for the host
     before giving up, since DACE sometimes indexes a target under a
     KIC/TIC/Gaia-style id rather than its common name. DACE is
     attempted for **every** Msini host -- not just those where stage 2
     named DACE explicitly -- because its public API is a plain
     target-name lookup that needs no textual clue, and an aggregated
     dataset there is valuable even when another source already exists,
     even if there are some duplicate RVs.

   Each downloaded file is saved to `downloaded_rv_tables/<host>/` with
   a commented header describing the source and every column's
   name/unit/meaning.

4. **Aggregates each host's downloaded table(s)** into a single
   analysis-ready file: standardizes time/RV/RV-error into BJD, RV (m/s),
   and RV error (m/s) -- checking each VizieR table's times against the
   range of real observation dates and correcting a mislabeled BJD offset
   (see "Time offsets" below); drops any DACE row superseded by a newer pipeline
   (DRS) reprocessing of the same observation (`is_latest_drs == False`);
   median-subtracts the RV column within each (table, instrument) group to
   remove pipeline-to-pipeline systemic offsets; and detects likely-duplicate
   RVs (same host and instrument family, timestamps within 90 seconds of
   each other, widened further for coarsely-rounded timestamps and for
   DACE exposure lengths -- see below),
   keeping only one "preferred" row per group per a configurable policy
   and dropping the rest, so the output has exactly one row per observation.
   Written to `aggregated_rv_tables/<host>_rvs_aggregated.csv` -- this is
   the file meant to be fed straight into RV-fitting tools like `radvel`.

## Why

NEA mass/orbit columns cite *a* reference, but that reference is often a
paper that *reused* archival RVs rather than publishing its own VizieR
table (common for nearby, well-studied stars). This pipeline chases that
chain down automatically instead of requiring a manual literature search
per target.

## Setup

```bash
pip install -e .
```

This installs the package in editable mode and adds five commands to your
shell: `rv-search-and-download` (the full pipeline) and `rv-vizier-search`,
`rv-ads-search`, `rv-download-tables`, `rv-aggregate-rvs` for running any
single stage on its own.

Get a free ADS API token from your [ADS account settings](https://ui.adsabs.harvard.edu/user/settings/token)
and export it -- needed for stage 2 (the VizieR-only stage 1 and DACE
queries don't need one):

```bash
export ADS_API_TOKEN=your_token_here
```

## Quick start

A tiny 3-system sample (`sample_data/sample_data.csv`) is bundled so you
can try the pipeline immediately -- it covers three different resolution
paths:

- **K2-138**: direct VizieR hit (Lopez et al. 2019, J/A+A/631/A90,
  194 rows) plus an independent DACE dataset (215 rows).
- **HD 20781**: no VizieR table; stage 2 finds CORALIE and HARPS named in
  the Udry et al. 2019 abstract (both are DACE-pipeline instruments), so
  stage 3 queries DACE directly (240 rows).
- **tau Cet**: no VizieR table; stage 2 finds HARPS in the Feng et al.
  2017 abstract, triggering a DACE query (20,202 rows -- tau Cet has
  extensive multi-decade HARPS coverage in the archive).

```bash
rv-search-and-download --catalog sample_data/sample_data.csv
```

Expected: all 3 hosts get at least one downloaded RV table (3/3), and a
matching `aggregated_rv_tables/<host>_rvs_aggregated.csv` for each.

You will see a harmless warning at startup about a missing `.dacerc` file
-- that file is only needed for authenticated/private DACE access; public
queries (which is all this pipeline does) work without it. You'll also see
a one-time message that `rv_aggregate_config.json` was created (see
"Duplicate-RV resolution policy" below) -- this is expected on a fresh run.

The `cache/` directory is populated on first run; subsequent runs against
the same or an overlapping catalog skip live network queries for any
bibcode already resolved.

### Running on your own data

Download a CSV from the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/)
(the "Planetary Systems Composite Parameters" table works well) and point
the pipeline at it. Both the raw archive export (with its leading `#`
metadata block) and a pre-stripped CSV are handled automatically.

```bash
rv-search-and-download --catalog PSCompPars_2026.01.14.csv --host "WASP-12,GJ 486"
```

Omit `--host` to process every host in the file -- for the full archive
(thousands of hosts) this means thousands of live VizieR/ADS requests, so
scoping to specific targets first is strongly recommended. Run
`rv-search-and-download --help` for all options.

### Using it as a library

```python
from rv_search_and_download import run_pipeline

result = run_pipeline(
    planet_catalog="sample_data/sample_data.csv",
    host="K2-138,HD 20781",
)
result["vizier_results"]      # DataFrame: one row per host/reference/matched-table
result["ads_instruments"]     # DataFrame: ADS/arXiv lookups (None if stage 2 wasn't needed)
result["downloaded_sources"]  # {hostname: [source dict, ...]} actually downloaded
result["aggregated_rvs"]      # {hostname: path} to each host's analysis-ready aggregated CSV
result["unresolved_hosts"]    # hosts with a reported Msini but no downloadable source
```

## Project layout

```
rv_search_and_download/
├── pyproject.toml
├── src/rv_search_and_download/
│   ├── vizier_search.py    # stage 1
│   ├── ads_search.py       # stage 2
│   ├── download.py         # stage 3
│   ├── aggregate.py        # stage 4
│   ├── aliases.py          # SIMBAD alias lookups, used by stage 3
│   └── pipeline.py         # run_pipeline() + the rv-search-and-download CLI
├── sample_data/
│   └── sample_data.csv     # tiny 3-system demo input
├── cache/                  # gitignored; bibcode -> lookup caches, created on first run
├── downloaded_rv_tables/   # gitignored; stage 3 output, created on first run
├── aggregated_rv_tables/   # gitignored; stage 4 output, created on first run
└── rv_aggregate_config.json  # auto-created on first run; local override of stage 4's duplicate-resolution policy
```

## How it works

| Stage | Module | Standalone command | What it does |
|---|---|---|---|
| 1 | `vizier_search.py` | `rv-vizier-search` | Parses every NEA reference column per host, queries VizieR by ADS bibcode (`-source=`), and flags tables that (a) are from a journal-published catalog (`J/` class), (b) match RV keywords in the title/description, and (c) have an actual RV column per the catalog's CDS ReadMe. Tables belonging to a different star in a shared multi-target catalog are excluded -- by hostname text match, by HD/HIP designation when the table is titled with a bare catalog number, or by any other recognized stellar designation (GJ, TOI, KOI, KIC, ...) the title names that isn't this host's own. Writes `vizier_rv_results.csv`. |
| 2 | `ads_search.py` | `rv-ads-search` | For hosts with an Msini-derived mass but no VizieR hit: searches the cited paper's ADS abstract (tier 1), then its arXiv full text via ar5iv.org if available (tier 2), then ADS's own full-text index (tier 3), for a named RV instrument/survey or a CLS/DACE mention. Writes `ads_rv_instruments.csv`. Skipped entirely if stage 1 already resolved every Msini host. |
| 3 | `download.py` | `rv-download-tables` | Resolves each host's concrete source(s) and downloads: direct VizieR table hits (filtering out any rows belonging to other stars if the fetched table actually combines several stars' RVs, matching by name, HD/HIP, or any SIMBAD-known alias -- see `aliases.py`), the Rosenthal+2021 CLS table (filtered per host), and DACE (queried for every Msini host regardless of whether stage 2 found an explicit DACE clue, retried under SIMBAD aliases if the host's own name returns nothing). |
| 4 | `aggregate.py` | `rv-aggregate-rvs` | Reads every downloaded table for a host (using the commented header `download.py` already wrote -- no re-querying VizieR/DACE), standardizes time/RV/RV-error into BJD/m/s/m/s, drops superseded DACE pipeline reprocessings (`is_latest_drs == False`), median-subtracts RV within each (table, instrument) group, detects likely-duplicate RVs across tables and drops every non-preferred row, and writes `aggregated_rv_tables/<host>_rvs_aggregated.csv`. |

Each stage caches its lookups by ADS bibcode under `cache/`
(`cache/vizier_bibcode_cache.json`, `cache/vizier_readme_cache.json`,
`cache/ads_abstract_cache.json`), so reruns -- even against a different
input catalog -- never re-query a paper you've already resolved.
Stage 3's SIMBAD alias lookups are cached the same way, by hostname,
under `cache/simbad_aliases_cache.json`.

Each of the four modules also works standalone via its own command
(see the table); `rv-search-and-download` just chains them together. See
the docstring at the top of each file (under `src/rv_search_and_download/`)
for its own `--flags`.

### Duplicate-RV resolution policy (stage 4)

Stage 4 detects likely-duplicate RVs as rows that share a host and
instrument and fall within 90 seconds of each other, *unless* they come
from the exact same (downloaded file, publication bibcode) pair -- two
close-together rows from the very same table and paper are a real,
intentional pair of observations from that pipeline, never a duplicate of
each other. This constraint is enforced even *transitively*: candidate
matches are merged closest-in-time first, and a merge is refused outright
if it would ever put two same-(file, bibcode) rows in one group, however
they'd otherwise get chained together through a third row from a
different source. This catches both:
- the common case of the same observation appearing in two different
  downloaded files (e.g. a VizieR table and DACE), and
- DACE re-publishing the same historical observations under a newer
  paper's bibcode *within the same downloaded `dace.csv`*, without
  removing the original paper's own copy -- confirmed for several hosts
  in testing (e.g. tau Cet's and HD 219134's HAMILTON data appearing under
  both Fischer et al. 2014 and Rosenthal et al. 2021).

The 90-second window itself is sized to absorb a real, bounded, named
systematic -- some pipelines report BJD on the UTC timescale, others on
the modern TDB/TT standard, a gap that's exactly the current leap-second
offset (69.184s since 2017, 67.184s as far back as 2012) -- confirmed
against a real pair: a Kepler-10 HARPS-N exposure differs by 67.64s
between Dumusque et al. 2014's VizieR BJD and DACE's own recomputed BJD
for the identical exposure. The window also widens further per-pair when
a source's timestamps are written with visibly less decimal precision
than the row it's being compared against (e.g. Batalha et al. 2011's
archival HIRES BJDs for Kepler-10 have only 2-3 decimal digits -- DACE has
since re-published the same exposures under Weiss et al. 2024 with 4-5 --
even 90s isn't always enough, since the coarser timestamp can be off by
its own rounding step on top of the timescale gap).

**Instrument families.** "Same instrument" means the same instrument
*family*, so versioned or differently spelled labels for one spectrograph
still match: DACE's HARPS03/HARPS15 match a paper's plain "HARPS",
ESPRESSO18/19 match "ESPRESSOpre", "CARM_VIS" is CARMENES, "HARPN" is
HARPS-N (`aggregate.instrument_family`). Each row keeps its own
`instrument` label in the output (so HARPS03 and HARPS15 still get
separate zero points downstream); the family used for matching is written
to a new `instrument_match` column. A table whose instrument can't be
named at all (a `table:<id>` pseudo-label, or bare "Pre"/"Post") is given
the family whose observations, in another source table, its timestamps
coincide with for at least half its rows -- or, failing that, another
unnamed table's whose timestamps it shares (two papers' tables of the
same data) (`aggregate.assign_match_families`).

**Multi-arm spectrographs.** CARMENES (VIS/NIR) and MAROON-X (red/blue)
give one RV per arm for the *same* exposure. Those are independent
measurements, not duplicates, so the arm -- read from the label or the
source table's file name ("CARM_VIS", "MAROON-X_r1", "..._rv_nir.csv") --
is part of the matching key ("CARMENES/VIS" vs "CARMENES/NIR").

**Exposure length.** DACE times are mid-exposure, but a paper's own table
may time the same exposure differently (L 98-59: J/AJ/170/154's HARPS
times sit 380-410 s from DACE's, for 900 s exposures). A DACE row with a
known `texp` may therefore match anything within half its exposure time
plus the 90-second window -- still less than the spacing of two
back-to-back exposures, so distinct observations aren't merged.

Exactly one row per duplicate group is kept, and the rest are dropped --
the aggregated output never contains more than one row per observation.
The kept row still carries a `duplicate_group` id (so you can see it had a
duplicate elsewhere that was dropped), and the file's header comment
records how many rows were dropped in total. Which row in a group is kept
is controlled by a small JSON config:

```json
{
  "duplicate_default": "prefer_source",
  "preferred_source_order": ["vizier", "dace"]
}
```

- `"duplicate_default": "prefer_source"` (the default) always prefers
  whichever source appears earliest in `preferred_source_order`. Within
  that same source (e.g. two different VizieR tables covering the same
  observation), the more recently published one wins.
- `"duplicate_default": "most_recent"` instead prefers whichever row's
  publication is more recent outright (parsed from its ADS bibcode, or the
  retrieval date as a fallback), regardless of source.

Stage 4 looks for `rv_aggregate_config.json` in the current directory
first (a per-project/per-directory override), then falls back to
`~/.config/rv_search_and_download/config.json` (a global default), then
its built-in defaults shown above. **If neither file exists, stage 4
writes `rv_aggregate_config.json` itself** with the active (default)
settings the first time it runs, and prints the path -- so the policy is
always a visible, editable file rather than a value buried in source code.
Edit it (or delete it to fall back to the built-in defaults), or run
`rv-aggregate-rvs --init-config global` to write the starter file
globally instead. The active policy and where it came from is also
printed at the start of every run.

### Time offsets (stage 4)

A VizieR table's time offset is read from its column description
("BJD-2400000", including thousands separators like "BJD-2,400,000.0";
an MJD column with no number means 2400000.5). Some tables mislabel it --
J/A+A/654/A104 says "BJD-2450000" but its values are BJD-2400000, which
would date its HARPS RVs to the 2140s. So every table's times are checked
against the plausible range of real observations (1900 to one year from
today); if the declared offset falls outside it, the one standard offset
(2400000, 2450000, or none) that falls inside is used instead, and the
correction is printed as a warning and recorded in the output header.

## Tests

```bash
pip install pytest
pytest tests/
```

## Known limitations

- The VizieR RV check is a two-step heuristic (keyword match on table
  title/description, then ReadMe column verification) and isn't a guarantee
  the table is the *exact* dataset behind a given mass measurement.
- The CDS ReadMe parser covers the common `J/` journal-catalog format; a
  ReadMe that can't be fetched or doesn't parse falls back to the title
  keyword match alone (noted in the output).
- The Rosenthal+2021 CLS filtering matches HD/GJ/HIP host names to the
  CPS identifier column; hosts with other designations (BD numbers, Giclas,
  lettered multiples) can't be isolated and are skipped rather than
  returning the whole-survey table.
- The generic multi-target table filter in stage 3 only recognizes a
  per-row id column named `Name`, `Star`, `Target`, `Object`, `Source`,
  `Syst`, or `System`; a table that identifies stars some other way (a
  different column name entirely) won't be detected as multi-target and
  could still be saved unfiltered. Row matching itself covers a host's
  common name, HD/HIP designation, and every other SIMBAD alias (KOI,
  KIC, TIC, Gaia, 2MASS, ...) -- but only if SIMBAD actually has that host
  on file and the table's id column uses one of those same designations
  (a different catalog entirely, e.g. BD/Giclas, still won't match).
- Stage 1's title-level multi-target exclusion (see "How it works" above)
  only recognizes a curated set of stellar designation prefixes
  (`vizier_search.DESIGNATION_PREFIXES`); a table titled for one specific
  *other* star using a prefix not in that list won't be excluded there,
  though stage 3's row-level filter (just above) can still catch it if
  the table also carries a recognized multi-target id column.
- DACE and VizieR are queried in public/anonymous mode; private or
  not-yet-public datasets won't be found.
- Hosts where only a bare, non-DACE instrument name was found (no VizieR
  table, no CLS/DACE, and DACE returned no data) are reported as unresolved
  -- there's no machine-readable location to fetch from without a manual
  archive lookup.
- Stage 4's duplicate detection requires knowing each row's instrument.
  DACE rows carry a real per-row instrument name. VizieR tables that
  carry their own per-row telescope/instrument column (literal text like
  a "Tel" column, or a numeric code explained in the column's own
  description, e.g. "Instr [-] - [1,2] Instrument (1: ELODIE, 2:
  CORALIE)") are read directly; a small hardcoded map translates a few
  telescope names to their one RV spectrograph (e.g. "HET" -> "HRS")
  when a table names the telescope rather than the instrument, and a
  separate hardcoded map (`aggregate.KNOWN_INSTRUMENT_CODE_LEGENDS`)
  covers a couple of specific tables whose code legend is documented only
  in the catalog's external CDS ReadMe footnote rather than inline in the
  column's own description (currently just Rosenthal et al. 2021's CLS
  table6, whose "Inst" codes -- k/j/apf/lick -- map to
  HIRES-PRE04/HIRES-POST04/APF/HAMILTON). Tables with none of the above
  fall back to a best-effort keyword match against known spectrograph
  names in the table's own *VizieR title* (download.py writes it into the
  saved file's header specifically so aggregate.py can use it -- a table's
  columns/id alone often don't name the instrument at all) and column
  descriptions, and a per-table placeholder label when that also fails --
  which means some VizieR/DACE pairs using the same underlying instrument
  still won't be recognized as possible duplicates. DACE's own instrument
  names are matched against this same keyword list via a small alias map
  (`aggregate.DACE_INSTRUMENT_ALIASES`, currently just DACE's bare
  "HARPN" -> the hyphenated "HARPS-N" everyone else uses) -- a different
  DACE/VizieR spelling of the same instrument that isn't in that map won't
  be recognized either.
- One DACE-internal data quirk is hardcoded around:
  `aggregate.DACE_BIBCODE_RJD_CORRECTIONS` corrects an exactly-50000-too-
  large `rjd` for every row DACE tags with bibcode 2014ApJ...789..154D
  (Dumusque et al. 2014's original Kepler-10 HARPS-N RVs) -- confirmed by
  matching fractional day and RV value against the independent VizieR
  mirror of the same dataset. There may be other DACE-tagged datasets with
  similar (uncorrected) timestamp issues that just haven't been noticed yet.

## License

MIT -- see [LICENSE](LICENSE).
