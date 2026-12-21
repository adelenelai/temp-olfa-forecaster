# Provenance of curated ingredient data

Checked 2026-12-18. **"Verified" means a source page was actually opened** in
that check; the value and URL are in `properties_curated.csv` (keyed by `pubchem_cid`)
(`vp_source`, `odt_source`, `vp_verified`, `odt_verified`). Nothing marked
verified comes from memory. Units: vapour pressure in Pa at 25 °C
(1 mmHg = 133.322 Pa); odour detection threshold in ppb v/v in **air**
(ppb = ng/L × 24.45 / MW).

Sources that could be opened: PubChem PUG-View (HSDB / ICSC experimental
values), ChemicalBook CAS pages (Pa values that look like REACH dossier
entries but are unlabelled), Parchem / Perflavory (Good Scents-format values,
often estimates), Kao product pages, Nagata 2003 triangle odour bag table
(Japan MoE), Symrise ingredient data sheets ("Threshold in Air"), Abraham
et al. 2012 dataset (via Pyrfume), Leffingwell chirality pages, Chapuis
(Firmenich) 2011 Perfumer & Flavorist. **Not reachable** (HTTP 403 or
captcha): The Good Scents Company, ECHA dossiers, RIFM monographs, PMC. Those
are the obvious next sources.

## Summary

| | vapour pressure | odour threshold |
|---|---|---|
| verified (source opened) | 17 / 17 | 6 / 16 odorants |
| high confidence | 6 | 0 |
| still a guess | 0 | 10 |

## Assumptions pending Adelene's confirmation

- **AUBEPINE PARA CRESOL = p-anisaldehyde** (Aubépine is the trade name for
  anisaldehyde; "para cresol" read as the p-cresol production route).
  Alternative **p-cresyl methyl ether** (4-methylanisole, CAS 104-93-8):
  Psat ≈ 152 Pa (1.14 mmHg, Haz-Map via PubChem, T unstated) vs 4.4 Pa for
  anisaldehyde, i.e. ~35x more volatile → a top note gone within minutes;
  threshold 1.2 ppb (ChemicalBook, unsourced) or 200 ppb (medium unstated).
- **PEACH PURE = gamma-undecalactone** only. It is a blend; supplier
  composition needed.

## Vapour pressures used by the model

Since 2026-12-21 (Adelene's decision), the model takes vapour pressure from
the automatic PubChem selection (`data/processed/properties_auto.csv`) for
the 8 ingredients that have one: Aubepine, benzyl acetate, benzyl benzoate,
dipentene, DPG, Fixolide, limonene, linalool. The curated values below remain
in use for the other 9, and for all odour thresholds and descriptors.

**Benzyl acetate: hand override** (`property_overrides.csv`, Adelene,
2026-12-21): 23.6 Pa (range 20–36). The automatic midpoint was 67 Pa,
pulled up by ICSC card 1331 ("Vapor pressure, Pa at 25 °C: 190", no cited
study). That value is inconsistent with NTP (1992), 1 mmHg (133 Pa) at 45 °C:
a vapour pressure cannot be higher at 25 °C than at 45 °C. HSDB 0.177 mmHg at
25 °C (Daubert & Danner 1989) is kept; the high end (~36 Pa) is the
Clausius–Clapeyron extrapolation of the NTP points (1 mmHg at 45 °C, 10 mmHg
at 87.6 °C) and the 212 °C boiling point to 25 °C.

## Odour data for stereo-unspecified identities

Rule (Adelene, 2026-12-21): for an identity whose stereochemistry is not
specified, odour thresholds and descriptors are pooled over the unspecified
record and every specific stereo form; the range runs from the lowest to the
highest value. Exception: a defined commercial blend (`mixture`) keeps the
values measured on the blend and is not pooled with the pure forms.

| ingredient | class | form-specific data | effect on the curated threshold |
|---|---|---|---|
| Dipentene (racemic limonene) | unspecified | (R) 200 ppb, (S) 500 ppb (Leffingwell); (R) 9,860 ppb, (S) 4,560 ppb (Abraham 2012) | range 20–9,860 ppb already covers both forms; **central 38 → 444 ppb** (pooled midpoint, sqrt(20 × 9,860)) |
| Linalool | unspecified | (R) 9–11 ppb, (S) 35–40 ppb in air (Christoph 1983, GC-O) | range 0.79–1,000 ppb already covers both forms; **central 10 → 28.1 ppb** (pooled midpoint, sqrt(0.79 × 1,000)) |
| Fixolide (tonalide) | unspecified | none found ((R) and (S) records in PubChem have no odour data) | none; threshold remains a guess |
| Hedione | **mixture** (was unspecified) | isomer recognition thresholds 15–240 ppb (Leffingwell) not pooled | none: the 0.030 ppb central was measured on the 10:90 cis:trans blend (Chapuis 2011) |

Central values (Adelene, 2026-12-21): for the pooled identities the
central threshold is the geometric midpoint of the pooled range, the same
rule as for other conflicting sources, rather than the value measured on the
unspecified material. This makes Mixture 1 open floral rather than citrus
(see docs/validation_protocol.md, priority 1).

PubChem's automatic retrieval adds nothing here: of the stereo forms
((R)/(S)-limonene, (R)/(S)-linalool, (R)/(S)-tonalide) only (R)-limonene has
an odour description ("citrus odor", same main note as the unspecified
record) and none has a threshold. No descriptor disagreement was flagged.

## Per ingredient

| ingredient | vapour pressure (Pa) | odour threshold (ppb) | notes / conflicts |
|---|---|---|---|
| Dipentene | 207 (HSDB, Boublik, extrapolated) – high | 444 (pooled midpoint; was 38, Nagata, air) – medium | Enantiomer thresholds 200–9,860 ppb (Leffingwell, Abraham): range covers them |
| Limonene | 264 (HSDB, Yaws) – high | 38 (Nagata) – medium | (R)-(+): 200 ppb Leffingwell vs 9,860 ppb Abraham – >100x conflict |
| Linalool | 21 (HSDB; ICSC) – high | 28.1 (pooled midpoint; was 10, Christoph GC-O: R 9–11, S 35–40) – low | Symrise 0.79 ppb vs Abraham/OECD ~1,000 ppb: ~1000x conflict |
| Benzyl acetate | 23.6 (HSDB, Daubert & Danner) – high | **guess** 10 | ICSC lists 190 Pa (outlier). No air threshold found |
| Aubepine (p-anisaldehyde) | 4.39 (HSDB, Ohe, extrapolated) – medium | **guess** 8 | ASSUMPTION identity (see above) |
| DMBCA | 2.9 (ChemicalBook 1.9–2.9) – medium | **guess** 20 | Parchem 6.7 Pa (likely estimate) |
| Allyl cyclohexyl propionate | 3.8 (ChemicalBook) – medium | 15.7 (Symrise, air) – medium | Parchem 1.23 Pa |
| Peach Pure (γ-undecalactone) | 0.30 (ChemicalBook 0.27, Parchem 0.36, Kao <0.55) – medium | **guess** 1 | ASSUMPTION identity |
| Hexyl salicylate | 0.077 (ChemicalBook @23 °C) – low | **guess** 50 | Parchem 2.7 Pa @20 °C **excluded**: higher than lighter esters |
| Benzyl benzoate | 0.030 (HSDB, Daubert & Danner) – high | **guess** 1000 | weak odour |
| Fixolide (tonalide) | 0.068 (HSDB, Balk & Ford 1999, T unstated) – medium | **guess** 1 | Leffingwell lists threshold "NA" |
| Hedione | 0.21 (ChemicalBook; Good Scents est 0.13) – medium | **0.030** (Firmenich, Chapuis 2011: 0.28 ng/L for 10:90 cis:trans) – medium | Was guessed at 10 ppb: **~300x correction**. Leffingwell 15–240 ppb are *recognition* thresholds of isomers. Medium "air" inferred from ng/L |
| Ambroxan | 0.066 (ChemicalBook; Kao <0.52) – medium | 0.65 (Symrise, air) – medium | Leffingwell (−) 0.3 / (+) 2.4 ppb. Parchem 1.2 Pa excluded (above Kao bound) |
| Evernyl | 0.002 (ChemicalBook @24 °C) – low | **guess** 1 | single unlabelled source |
| DPG | 4.25 (HSDB, Daubert & Danner; CRC; ICSC 4 Pa) – high | n/a (odourless) | Was 1.5 Pa: **~3x correction**, evaporates faster |
| Ethyl maltol | 0.2 (ChemicalBook @24 °C) – low | **guess** 20 | Parchem 0.029 Pa |
| Safranal | 15 (ChemicalBook 10.3 @20 °C; Parchem 17.9) – medium | **guess** 1 | only an unopened snippet (~0.5–1 ppb) |

Remaining guesses (odour thresholds): benzyl acetate, p-anisaldehyde, DMBCA,
γ-undecalactone, hexyl salicylate, benzyl benzoate, tonalide, Evernyl,
ethyl maltol, safranal.
