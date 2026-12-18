
# Temporal Olfactory Forecaster — Chemical Enrichment MVP

A reproducible starter codebase for ingesting Givaudan's two formula worksheets,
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

## Quick start

Python 3.10+ recommended.

```bash
python -m venv .venv
source .venv/bin/activate       # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

### 1. Ingest the supplied workbook

```bash
python -m src.cli ingest \
  --input "data/raw/Lead DS - Technical Case Study - Data.xlsx"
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

The resolver uses exact ingredient strings as search terms. Candidate results
must be reviewed; an API match is not proof that a commercial ingredient has
that composition.

PubChem PUG REST documentation:
https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest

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
