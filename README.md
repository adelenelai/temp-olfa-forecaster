
# Temporal Olfactory Forecaster — Chemical Enrichment MVP

A reproducible starter codebase for ingesting the task's two formula worksheets,
normalising ingredient records, querying PubChem for candidate identities, and
retrieving molecular properties **only after a human has approved an identity**.

## What this project does

1. Reads every worksheet in the supplied Excel workbook.
2. Converts the formula sheets into a long-format table.
3. Validates ingredient names, numeric percentages, duplicates and formula totals.
4. Creates an ingredient registry with unresolved identity status.
5. Queries PubChem PUG REST for candidate compound CIDs (optional online step).
6. Exports candidates for human review; it never silently chooses the first match.
7. Retrieves basic molecular properties for rows explicitly marked `verified`.
8. Preserves source and review fields, and keeps unresolved commercial ingredients.

## What it deliberately does not claim to do

- It does not automatically establish that a trade name is a pure chemical.
- It does not retrieve or infer vapour pressure, odor thresholds, or odor descriptors.
- It does not calculate evaporation or perceived fragrance intensity.
- PubChem search results are candidates, not identity confirmation.

These limitations are intentional. Supplier documentation and expert review are
needed for proprietary ingredients, mixtures, grades, stereoisomers and trade names.

## Data flow, from Excel to forecast

```
Excel BOM -> ingest -> resolve -> human sign-off -> enrich -> [hand-curated properties] -> forecast / app
```

- **ingest:** names, weights, totals check, ingredient registry.
- **resolve:** PubChem candidates found by exact name, then cleaned name, then
  alias table. Rules only, no AI.
- **human sign-off (manual):** set `match_status = verified` in
  `data/processed/identity_overrides.csv`.
- **enrich:** PubChem molecular weight, SMILES and IUPAC name for verified
  identities, written to `data/processed/chemical_properties.csv`.
- **hand-curated properties (manual):** `data/curated/properties_curated.csv`,
  keyed by `pubchem_cid`. It holds vapour pressure, odour threshold (each with
  low / central / high), descriptors, role, sources and confidence. These are
  not retrieved automatically.
- **forecast / app:** `load_inputs` in `src/model/forecast.py` joins BOM name,
  verified CID, enriched MW, and the curated properties for that CID. Molecular
  weight comes from `enrich`, not from the curated table.
- **What stops the run:** an ingredient that is missing from the sign-off sheet,
  not verified, not enriched, or without a curated property row stops the run
  with a message naming the step to do.
- **Blends:** a blend modelled by one compound (Peach Pure as
  gamma-undecalactone) uses that compound's CID.

### Automated property retrieval

```bash
python -m src.cli fetch-properties          # add --refresh to ignore the cache
```

For each verified identity, this command fetches the PubChem PUG-View sections
*Vapor Pressure*, *Odor Threshold* and *Odor*. Responses are cached in
`data/cache/pubchem_pugview/`. It writes:
- `data/processed/property_evidence.csv`: every entry, with value, unit,
  converted value (Pa or ppb), temperature, measured or estimated, source, URL
  and original text. Unparsed entries are kept with `parse_ok = False`.
- `data/processed/properties_auto.csv`: one selected value per property.
  - Vapour pressure: measured values at 20–30 °C are preferred.
  - central = geometric midpoint of min and max; low = min; high = max.
  - Descriptors are odour words taken from the *Odor* text.
  - Hand overrides in `data/curated/property_overrides.csv` are applied on top,
    with source "hand override (Adelene)".
- `data/processed/property_comparison.csv` and `docs/property_comparison.md`:
  auto values compared with the curated table.

**Isomers.** `identity_specificity` in `identity_overrides.csv` is one of:
- `exact_isomer`: the structure, including any stereochemistry, is fully defined;
- `unspecified`: racemate, or stereochemistry not given;
- `mixture`: a defined commercial blend (DPG, Hedione 10:90 cis:trans, Peach Pure).

Vapour pressure is pooled with the stereo-unspecified parent CID, because
stereoisomers share it. Odour data depend on the class:
- `unspecified`: the material could be any stereo form, so odour thresholds
  and descriptors are **pooled** over the unspecified record and every fully
  defined stereo form (e.g. (R)- and (S)-limonene; isotope-labelled records
  excluded). Central = geometric midpoint of min and max, range = min to max.
  If the forms' main odour words differ, the descriptors are flagged
  "forms disagree on main note - human check".
- `mixture`: values measured on the blend itself; never pooled with the pure
  forms. Treated as one component and flagged as an approximation.
- `exact_isomer`: that isomer's own data. If it has no threshold, the
  parent's is used, with the range widened 10× each side and a flag.

The same rule is applied by hand to the curated thresholds the model uses;
see `data/curated/PROVENANCE.md`.

**RDKit** is used only to standardise structures (largest fragment, neutral,
canonical), give a connectivity key for spotting stereoisomers, and run
plausibility checks. It does not predict properties.

**What the forecast uses.** Vapour pressure (central, low, high) comes from
`properties_auto.csv` where PubChem has a value (8 of 17 ingredients), from
the curated table otherwise. A hand override in `property_overrides.csv` wins
over both. Odour thresholds and descriptors always come from the curated
table. The source used per ingredient is in column `vp_source_used` and shown
in the app's Data quality tab.

The one-off migration that seeded the sign-off sheet for the case study is
described separately below. It is not part of this flow.

## Quick start

Python 3.10+ recommended.

```bash
python -m venv .venv
source .venv/bin/activate       # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

### 1. Ingest the supplied workbook

```bash
python -m src.cli ingest          # --input defaults to the case-study workbook in data/raw
```

Outputs:
- `data/processed/formulas_clean.csv`
- `data/processed/ingredient_registry.csv`
- `data/processed/validation_report.json`

### 2. Query PubChem for candidate identities

Internet access is required for this step.

```bash
python -m src.cli resolve
```

Outputs:
- `data/candidates/pubchem_candidates.csv`
- `data/candidates/pubchem_search_log.csv`

Resolution is rules-based, with no AI involved. For each BOM name, PubChem is searched along
these routes in order, stopping at the first that returns a CID. The route and
search term are logged per ingredient (`pubchem_route`, `search_route`).
1. `exact`: the name as written.
2. `cleaned`: grade words (`GRADE_WORDS` in `src/config.py`: SYNTHETIC,
   EXTRA, PURE, NATURAL, FCC, ...) removed and spacing normalised, e.g.
   "LINALOOL SYNTHETIC" becomes "linalool".
3. `alias_cas`, then `alias_name`: the hand-written trade-name table
   `data/reference/aliases.csv` (trade_name, search_name, cas, kind, note,
   source). A row of kind `blend` (Peach Pure) means there is no single identity:
   PubChem is skipped and Scento is searched instead.

On the case-study BOM, 16 of 17 resolve: 12 by exact name, 2 by cleaned name
(Linalool Synthetic, Benzyl Acetate Extra) and 2 by alias CAS (Aubepine, DPG).
Peach Pure is a blend.

Candidate results must be reviewed. An API match is not proof that a commercial
ingredient has that composition.

*Future extension:* AI-assisted resolution through the Anthropic API for
names that no rule resolves. A commented placeholder in
`search_pubchem_material` (`src/resolution.py`) describes the design:
- the model proposes a name or CAS, single molecule or blend, alternatives and a confidence;
- every proposal is checked against PubChem;
- survivors are written as `ai_suggested`, never `verified`;
- prompts and responses are logged and cached.

PubChem PUG REST documentation:
https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest

### CAS input

A BOM row gives either an ingredient name or a CAS number in the
`Ingredient` column (or in an optional `CAS` column when `Ingredient` is
empty), never both. Rules (`src/cas.py`):

- **Detection:** a cell matching `NNNNNNN-NN-R` (2-7, 2, 1 digits) is a CAS.
- **Checksum:** the other digits, right to left, times 1, 2, 3, ...; the
  sum mod 10 must equal the last digit (7732-18-5: 105 -> 5). A wrong check
  digit is reported in `validation_report.json` as `invalid_cas_checksum`,
  gets `match_status = invalid_cas_checksum` in the sign-off sheet, and is
  **not looked up**. The other rows carry on.
- **Lookup:** a valid CAS is searched in PubChem (route `cas`). Every CID
  returned is kept as a candidate. Not found: "valid CAS format, not found in
  PubChem" (often a natural extract, or a deleted number).
- **Does the CAS give the specific isomer?** Not always. Each candidate's
  PubChem structure is graded with RDKit: `exact_isomer` (all stereo
  defined, or none), `unspecified` (e.g. 138-86-3 limonene) or `mixture`
  (several components, e.g. 25265-71-8 DPG). The grade is written to the
  sign-off sheet as `identity_specificity_suggested`: a suggestion only,
  nothing is verified automatically.
- **No single structure** (mixture record, extract): "no single identity -
  human must choose representative molecule", as for Peach Pure.

Try it without touching the case-study files:

```bash
python -m src.cli ingest --input data/raw/example_cas_bom.xlsx --workdir /tmp/cas_demo
python -m src.cli resolve --workdir /tmp/cas_demo
```

### 3. Review candidate identities

Open `data/candidates/pubchem_candidates.csv`. For each ingredient, inspect:
- candidate CID,
- returned IUPAC name,
- molecular formula and weight (when available),
- synonyms returned by PubChem.

Then edit `data/processed/identity_overrides.csv`.

Set `match_status` to `verified` only when you have independently confirmed the
identity against supplier documentation, a reliable reference, or an expert.
Populate `pubchem_cid` only for a confirmed record. For mixtures or unresolved
trade names, leave CID blank and set `match_status` to `unresolved` or
`mixture`.

Example:

```csv
ingredient_raw,pubchem_cid,match_status,ingredient_type,review_notes,reviewed_by
LIMONENE,22311,verified,pure_compound,Confirmed against supplier SDS,Reviewer
PEACH PURE,,mixture,commercial_mixture,Composition not supplied,Reviewer
```

The example CID is illustrative; verify the record before using it.

### 4. Retrieve properties for verified identities

```bash
python -m src.cli enrich
```

Outputs:
- `data/processed/chemical_properties.csv`
- `data/processed/enrichment_log.csv`

Only rows marked `verified` with a valid CID are queried. Unresolved and mixture
rows remain in the registry and are listed in the log.

### One-off migration (case study only)

This step is not part of the regular pipeline (ingest → resolve → human review → enrich).
The model and its hand-curated ingredient table
(then `data/curated/ingredients_curated.csv`, now `properties_curated.csv`;
built with AI help from Claude) were
built before identity sign-off was finished. For the two case-study formulas,
the sign-off sheet was therefore seeded once from that table:

```bash
python -m src.cli migrate-curated-identities
```

It writes the CID, CAS, name and SMILES into `identity_overrides.csv` with
`match_status = ai_suggested` and `reviewed_by = AI-assisted curation
(Claude)`, plus an `ai_check` column:
- "agrees with PubChem candidate";
- "DISAGREES with PubChem candidate: ...";
- "doubtful: ...", for blends, isomer mixtures, assumptions, or identities not marked high confidence.

Rows already marked `verified` are never changed. `ingest` keeps all review
columns when it re-runs, and `enrich` ignores `ai_suggested` rows until a
person changes them to `verified`. New formulas should not use this command;
they go through `resolve` and human review.

### 5. Run tests

```bash
pytest -q
```

## Data model

### formulas_clean.csv
One row per ingredient per mixture:
- `mixture_id`
- `ingredient_raw`
- `ingredient_normalized`
- `weight_pct`
- `source_sheet`
- `source_row`

### ingredient_registry.csv
One row per distinct raw ingredient:
- `ingredient_id`
- `ingredient_raw`
- `ingredient_normalized`
- `cas_number`
- `pubchem_cid`
- `match_status`
- `ingredient_type`
- `review_notes`
- `reviewed_by`

### identity_overrides.csv
Human-reviewed mapping table. It is deliberately separate from API search
results so that automated candidates cannot become verified identities by
accident.

### chemical_properties.csv
One row per verified PubChem CID with:
- molecular formula
- molecular weight
- IUPAC name
- canonical/connectivity SMILES (when returned)
- isomeric SMILES (when returned)
- PubChem CID and source URL

## Important scientific cautions

- Weight percentage is not mole fraction. Convert using molecular weights
  before using Raoult's law.
- A commercial mixture cannot be represented faithfully by one CID or one
  molecular structure.
- Vapour pressure is temperature-dependent and may be reported as measured or
  estimated. Keep measurement temperature, units, method and provenance.
- Odor thresholds depend on matrix, measurement method and population. Air and
  water thresholds are not interchangeable.
- Molecular weight alone does not determine volatility.
- PubChem records can have multiple synonyms and stereochemical variants.
  Identity resolution needs human review.

## Project structure

```text
src/
  cli.py              Command-line entry points
  config.py           Paths and defaults
  ingestion.py        Workbook ingestion and validation
  registry.py         Registry and review template
  pubchem.py          PubChem PUG REST client
  resolution.py       Candidate search workflow
  enrichment.py       Verified-identity property retrieval
tests/
  test_ingestion.py
data/
  raw/
  processed/
  candidates/
```

## Reproducibility and API etiquette

The PubChem client has request timeouts, a small delay between calls, and
handles 404 responses. For larger workloads, add persistent caching and comply
with PubChem's current usage guidance. Do not repeatedly query the same names
unnecessarily.

---

# Temporal forecast model (v0.1)

A deliberately simple, interpretable first model that predicts how each
ingredient evaporates, what reaches the nose, how strong it smells and which
notes dominate over time. Every parameter is in `src/model/config.py`.

## Run it

```bash
conda activate givaudan-rdkit-2026091   # needs pandas, numpy, matplotlib, openpyxl
python -m src.cli forecast              # optional (sensitivity): --n-mc 500 --psychophysics stevens
pytest -q
```

Outputs in `outputs/`:

| file | content |
|---|---|
| `test_mixture_N_headspace.png` | headspace ppb per ingredient vs time (central vapour pressures, no band) |
| `test_mixture_N_intensity.png` | perceived intensity per ingredient vs time (band = low/high odour-threshold scenarios) |
| `test_mixture_N_dose_response.png` | dose-response curve with each odorant placed on it at 1 h |
| `test_mixture_N_notes.png` | note-profile shares and note intensities vs time |
| `forecast_ingredient_summary.csv` | mole fraction, t50, initial odour value, last time perceived |
| `forecast_notes_summary.csv` | top-3 notes at 1 min, 15 min, 1 h, 6 h, 24 h with bands |
| `forecast_timeseries.csv`, `forecast_notes.csv` | full time series (not committed; regenerate in seconds) |

## Demo app (for perfumers)

```bash
conda activate givaudan-rdkit-2026091   # streamlit + plotly installed there
streamlit run app.py                    # opens http://localhost:8501
```

Sidebar (kept simple for perfumers): pick a mixture; a dose slider per
ingredient ("Keep formula total at 100 %" on = raising one ingredient lowers
the others, same amount applied; off = extra material is added on top);
skin / blotter temperature (vapour pressures scaled from 25 °C with one
generic ΔHvap = 60 kJ/mol); amount applied; a **Time axis: Log / Linear**
switch (default log, 1 s-48 h, which spreads out the first minutes; linear
shows 0-48 h in clock time) that applies to every time chart. Below them a short
**"Model assumptions"** text lists the fixed constants (no controls):
evaporation rate constant k = 0.005 m/s, fraction of vapour reaching the
nose = 1, Hill dose-response with exponent n = 0.5 and half-max at odour
value 100. Change them in
`src/model/config.py`; vapour pressures and thresholds are edited in
`data/curated/properties_curated.csv`. The Stevens law remains available
for sensitivity checks via `python -m src.cli forecast --psychophysics stevens`.

The first tab is the deliverable, **"1 · Forecast"** (dominant notes over time):
1. a dominant-note ribbon (strongest and 2nd-strongest note at each moment;
   grey = nothing above intensity 0.5) stacked on the same time axis as
2. note-intensity curves for the top N notes (slider, default 5) with bands from
   the low/high odour-threshold scenarios. Both are one linked figure: hovering anywhere draws a
   vertical line through both panels and lists the time, the strongest and
   runner-up note and every note's intensity at that moment;
3. a dashed **overall strength** line = intensity of the strongest single
   ingredient. Blends are hypo-additive (they smell close to their strongest
   component, not the sum), so the max is the simplest defensible rule; it
   makes the fading of the whole fragrance visible;
4. a top-3 table at 1 min, 15 min, 1 h, 6 h, 24 h; the note-profile share
   chart and heat map sit in an expander (the share chart always sums to
   100 %, so it hides fading).

The other tabs explain and qualify it: "2 · Baseline" (the simpler
baseline model's strongest note next to the full model's), "3 · Headspace"
(physics), "4 · Intensity" (dose-response: intensity over time plus
the fixed Hill dose-response curve itself, intensity vs odour value on a log axis, with
every odorant placed on it at a chosen time and whiskers for the odour value at its high and low threshold) and "5 · Data
quality" (value, range, source, confidence, verified flag).
The static `outputs/*_notes.png` follow the same layout.

## The four steps

**(a) Liquid phase / evaporation** (`src/model/physics.py`). wt% -> moles per
m2 of film (load 1 mg/cm2). Each component evaporates at
`dn_i/dt = -k * x_i * Psat_i / (R T)` (mass flux `k x_i Psat_i MW_i / RT`),
with `x_i` the current mole fraction (Raoult's law, activity coefficients = 1)
and a single gas-side mass-transfer coefficient `k = 0.005 m/s`. Integrated
with a positive, monotone semi-implicit scheme. Because total flux does not
fall as the film thins, the film dries in finite time; below 1e-6 of the
initial moles it is treated as dry. **All time scales scale with
load / k**, so absolute times are indicative; relative ordering is robust.

**(b) Headspace.** Equilibrium vapour just above the film:
`p_i = x_i Psat_i`, `C_i = x_i Psat_i MW_i / RT` (reported in ng/L) and in ppb
(v/v). `nose_dilution` (default 1 = blotter sniff) scales what reaches the nose.

**(c) Perceived intensity** (`src/model/perception.py`). Odour value
`OV = C_ppb / ODT_ppb`. Default psychophysics is a Hill curve
`I = 10 * OV^0.5 / (OV^0.5 + 100^0.5)` (bounded 0-10, ~0.9 at threshold,
half-max at OV = 100). A Stevens power law (`I = OV^0.5` above threshold) is
available with `--psychophysics stevens`. Solvents (no threshold) give 0.

**(d) Notes.** Each ingredient has 2-4 ordered descriptors. It counts 100 %
for its main (first) descriptor (`descriptor_rank_weights = (1, 0, 0, 0)` in
`config.py`). Within a note the **odour values** are added, then the
dose-response curve is applied once: `I_note = Hill(sum_i OV_i)`. A note
therefore saturates at 10 just like a single ingredient, and one very potent
ingredient is not outvoted by several moderate ones (two equal ingredients give
Hill(2 OV), not 2 Hill(OV)). Simple additivity of odour values is an assumption. Future versions could split each ingredient's intensity across all its descriptors with weights (e.g. 1 / 0.6 / 0.4 / 0.25) instead of using the main descriptor only.
Setting `descriptor_rank_weights = (1, 0.6, 0.4, 0.25)` already does this
(weights normalised per ingredient). Ingredients are classed top / heart / base by time to 50 %
mass evaporated (<= 0.5 h, <= 6 h, > 6 h).

**Uncertainty.** Three deterministic runs that differ only in the odour
thresholds: central (the lines), every ingredient at its low threshold
(strongest perception) and every ingredient at its high threshold (weakest
perception). Bands are the min and max of the three runs at each time.
Vapour pressures stay central in all three runs, so evaporation, headspace
and time to 50 % evaporated have no band. This is a limitation, but the
vapour-pressure ranges are much narrower than the threshold ranges (mostly
under 3x, against 10-1000x for thresholds). The bands are extreme scenarios
(every ingredient at the same end of its range at once), not percentiles,
so they are wider than the earlier 5-95 % Monte Carlo bands.

## Baseline model (for comparison)

`src/model/baseline.py` is a deliberately simpler model; the app tab
"2 · Baseline" puts its strongest note over time next to the full model's.

- **Evaporation:** each ingredient decays on its own, `n_i(t) = n_i0 · exp(-k_i t)`
  with `k_i = k_mt · Psat_i / (R T N0)`. At t = 0 this matches the full model's
  rate, but the mixture's composition is frozen at the start. There is no solvent
  effect, no enrichment of base notes and no drying out.
- **Headspace:** `p_i = (n_i / N0) · Psat_i`.
- **Perception:** Fechner's law, `I = log10(OV)` when OV > 1, otherwise 0. There is no saturation.
- **Notes:** the strongest single ingredient's main descriptor wins; there is
  no summing over ingredients. Both models use the main descriptor only.
- **No uncertainty bands:** it uses central values only.

Its intensity scale differs from the full model's, so compare which note leads
and when, not absolute strength.

## Validation

[docs/validation_protocol.md](docs/validation_protocol.md) proposes how
chemistry (gravimetry, headspace GC-MS) and sensory (thresholds,
dose-response, Temporal Dominance of Sensations) experts could validate each
step of the model. It includes a dose-change test that separates the full
model from the baseline.

## Data provenance

Values were checked against sources on 2026-12-18; see
`data/curated/PROVENANCE.md` for every source, conflict and exclusion.
All 17 vapour pressures now come from a source that was opened (PubChem/HSDB,
ChemicalBook, supplier pages); 6 of 16 odour thresholds do (Nagata 2003,
Symrise data sheets, Firmenich/Chapuis 2011, Leffingwell, Abraham 2012). The
other 10 thresholds are still guesses and are flagged `guess`.

`data/curated/properties_curated.csv` holds one row per verified identity,
keyed by `pubchem_cid`, with a reference name, CAS, vapour pressure at 25 C (Pa), odour detection threshold in air (ppb v/v), and
ordered descriptors. Molecular weight and SMILES are no longer kept here;
they come from `enrich` (`data/processed/chemical_properties.csv`). **Every value has its own source, confidence column**
(high / medium / low / guess) **and a verified flag** (source opened or not).
The ranges cover conflicting sources, and the bands in the plots show what
that costs.

Identity decisions worth reviewing:
- **ASSUMPTION (pending confirmation)** `AUBEPINE PARA CRESOL` -> p-anisaldehyde (Aubepine is the anisaldehyde trade
  name; "para cresol" read as the production route). If it is actually
  p-cresyl methyl ether, it becomes a much more volatile top note.
- **ASSUMPTION (pending confirmation)** `PEACH PURE` is a blend; modelled by gamma-undecalactone as a stand-in.
- `FIXOLIDE` -> tonalide (AHTN). `DPG` -> 1,1'-oxydi-2-propanol (CID 8087).
  The CAS 25265-71-8 PubChem record (CID 134692469) is a two-isomer record
  with MW 268 and must not be used for mole fractions.
- `DPG` is a solvent: no odour, but it takes ~46 % of the moles in
  Mixture 2, dilutes every odorant and evaporates (t50 ~1.2 h with
  4.0 Pa from PubChem/HSDB), which *raises* the odorants' headspace as it leaves.

Identity resolution now also tries an alias table
(`PUBCHEM_SEARCH_ALIASES` in `src/resolution.py`) when the exact name fails,
and requests PubChem's current SMILES property names
(`ConnectivitySMILES`, `SMILES`).

## Limitations (what v0.1 does not do)

- Ideal solution: no activity coefficients (UNIFAC would be the next step;
  polar solvent DPG with hydrophobic musks is far from ideal).
- One mass-transfer coefficient, constant 25 C, no skin absorption, no
  substrate retention, no Psat(T) correction for skin temperature.
- Each ingredient is perceived independently: no masking, synergy,
  adaptation or mixture suppression. Odour values add within a note (simple
  additivity), which still favours notes that many ingredients share.
- Odour thresholds vary by orders of magnitude across methods and people;
  specific anosmias (e.g. musks, Ambroxan) are common.
- Blends (Peach Pure) are represented by one component.
- No calibration against sensory panel or GC headspace data yet; that is
  the obvious validation step.
