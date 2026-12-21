from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
PROCESSED_DIR = DATA_DIR / "processed"
CANDIDATES_DIR = DATA_DIR / "candidates"

FORMULAS_FILE = PROCESSED_DIR / "formulas_clean.csv"
REGISTRY_FILE = PROCESSED_DIR / "ingredient_registry.csv"
VALIDATION_FILE = PROCESSED_DIR / "validation_report.json"
OVERRIDES_FILE = PROCESSED_DIR / "identity_overrides.csv"
CANDIDATES_FILE = CANDIDATES_DIR / "pubchem_candidates.csv"
SEARCH_LOG_FILE = CANDIDATES_DIR / "pubchem_search_log.csv"
PROPERTIES_FILE = PROCESSED_DIR / "chemical_properties.csv"
ENRICHMENT_LOG_FILE = PROCESSED_DIR / "enrichment_log.csv"

for directory in (RAW_DIR, PROCESSED_DIR, CANDIDATES_DIR):
    directory.mkdir(parents=True, exist_ok=True)

REFERENCE_DIR = DATA_DIR / "reference"
ALIASES_FILE = REFERENCE_DIR / "aliases.csv"
CURATED_FILE = DATA_DIR / "curated" / "properties_curated.csv"

# Grade / quality words removed from a BOM name before the second PubChem
# search ("LINALOOL SYNTHETIC" -> "linalool"). Keep this list small.
GRADE_WORDS = ("SYNTHETIC", "SYNTH", "EXTRA", "PURE", "NATURAL", "NAT", "FCC", "REFINED", "RECTIFIED")

PUGVIEW_CACHE_DIR = DATA_DIR / "cache" / "pubchem_pugview"
EVIDENCE_FILE = PROCESSED_DIR / "property_evidence.csv"
AUTO_PROPERTIES_FILE = PROCESSED_DIR / "properties_auto.csv"
PROPERTY_OVERRIDES_FILE = DATA_DIR / "curated" / "property_overrides.csv"
COMPARISON_FILE = PROCESSED_DIR / "property_comparison.csv"
COMPARISON_DOC = PROJECT_ROOT / "docs" / "property_comparison.md"
