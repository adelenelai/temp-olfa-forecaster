"""ONE-OFF MIGRATION (case study only): seed identity_overrides.csv from the curated table.

Not part of the regular pipeline (ingest -> resolve -> human review -> enrich).
It exists only because the model and its hand-curated ingredient table were
built before the identity sign-off step was finished, so the two case-study
formulas are back-filled once. New formulas go through resolve and human
review instead; this module is not needed for them.

The curated table (now data/curated/properties_curated.csv, keyed by pubchem_cid) was built with AI help
(Claude) from PubChem and opened sources. This step copies its identities into
the sign-off sheet as match_status = "ai_suggested" - never "verified" - and
compares each one with the rules-based PubChem candidates:

  ai_check = "agrees with PubChem candidate"
           | "DISAGREES with PubChem candidate: ..."
           | "doubtful: ..."   (blend, isomer mixture, assumption, or not high confidence)

Rows a human has already marked "verified" are left untouched.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

AI_STATUS = "ai_suggested"
AI_REVIEWER = "AI-assisted curation (Claude)"


def _cid(value) -> str:
    try:
        return str(int(float(value)))
    except (TypeError, ValueError):
        return ""


def ai_check(curated_row: pd.Series, candidate_cids: list[str], alias: dict) -> str:
    """One-line flag comparing the curated identity with PubChem candidates."""
    cid = _cid(curated_row.get("pubchem_cid"))
    doubts = []
    kind = alias.get("kind", "")
    if kind in ("blend", "isomer_mixture"):
        doubts.append(f"{kind.replace('_', ' ')}: {alias.get('note', '')}".strip())
    basis = str(curated_row.get("identity_basis", ""))
    conf = str(curated_row.get("identity_confidence", ""))
    if basis.upper().startswith("ASSUMPTION") and not doubts:
        doubts.append(basis)
    if conf and conf != "high" and not doubts:
        doubts.append(f"identity confidence {conf}: {alias.get('note', '') or basis}")

    if not candidate_cids:
        match = "no PubChem candidate"
    elif cid in candidate_cids:
        match = "agrees with PubChem candidate"
    else:
        match = f"DISAGREES with PubChem candidate: curated CID {cid} vs PubChem CID {', '.join(candidate_cids)}"

    if match.startswith("DISAGREES"):
        return match + (f"; doubtful: {'; '.join(doubts)}" if doubts else "")
    if doubts:
        return f"doubtful: {'; '.join(doubts)} ({match})"
    return match


def prefill_identities(
    overrides: pd.DataFrame,
    curated: pd.DataFrame,
    candidates: pd.DataFrame,
    aliases: dict[str, dict],
) -> pd.DataFrame:
    out = overrides.copy().fillna("")
    for col in ("identity_name", "smiles", "ai_check"):
        if col not in out:
            out[col] = ""
    cur = curated.set_index("reference_name" if "reference_name" in curated else "ingredient_raw")
    cand_cids: dict[str, list[str]] = {}
    if not candidates.empty and "cid" in candidates:
        for name, grp in candidates.groupby("ingredient_raw"):
            cand_cids[name] = [_cid(c) for c in grp["cid"] if _cid(c)]

    for i, row in out.iterrows():
        name = row["ingredient_raw"]
        if str(row.get("match_status", "")).strip().lower() == "verified" or name not in cur.index:
            continue
        c = cur.loc[name]
        alias = aliases.get(name.upper(), {})
        out.at[i, "cas_number"] = c.get("cas_number", "")
        out.at[i, "pubchem_cid"] = _cid(c.get("pubchem_cid"))
        out.at[i, "identity_name"] = c.get("identity_name", "")
        out.at[i, "smiles"] = c.get("smiles", "")
        out.at[i, "ingredient_type"] = "solvent" if c.get("role") == "solvent" else (alias.get("kind") or "compound")
        out.at[i, "match_status"] = AI_STATUS
        out.at[i, "reviewed_by"] = AI_REVIEWER
        out.at[i, "ai_check"] = ai_check(c, cand_cids.get(name, []), alias)
    return out


def run_prefill(overrides_file: Path, curated_file: Path, candidates_file: Path, aliases: dict) -> pd.DataFrame:
    overrides = pd.read_csv(overrides_file, dtype=str).fillna("")
    curated = pd.read_csv(curated_file, dtype=str).fillna("")
    candidates = pd.read_csv(candidates_file, dtype=str).fillna("") if Path(candidates_file).exists() else pd.DataFrame()
    out = prefill_identities(overrides, curated, candidates, aliases)
    out.to_csv(overrides_file, index=False)
    return out
