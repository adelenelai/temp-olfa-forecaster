"""Automated property retrieval from PubChem PUG-View (evidence + comparison only).

For each verified identity this fetches the PUG-View sections "Vapor Pressure",
"Odor Threshold" and "Odor", parses every entry it can, and writes:

  data/processed/property_evidence.csv   every entry, parsed or not (parse_ok)
  data/processed/properties_auto.csv     one selected value per ingredient + property
  data/processed/property_comparison.csv auto values vs data/curated/properties_curated.csv

The forecast reads only the vapour pressures from properties_auto.csv (where present);
thresholds and descriptors stay curated. See load_inputs in src/model/forecast.py.

Isomers (identity_specificity in identity_overrides.csv):
  - vapour pressure is pooled with the stereo-unspecified parent CID (same InChIKey
    connectivity block), because stereoisomers share vapour pressure;
  - unspecified (racemate / stereo not given): odour threshold and descriptors are
    POOLED over the unspecified record and every specific stereo form (e.g. (R) and
    (S)), because the material could be any of them. Central = geometric midpoint
    of min and max, range = min to max. If the forms' main odour words differ, the
    descriptors are flagged for a human check;
  - exact_isomer: odour data from that isomer only. If it has none, the parent's
    threshold is used with its range widened 10x each side and flagged;
  - mixture (a defined commercial blend, e.g. DPG, Hedione 10:90 cis:trans): values
    measured on the mixture itself, never pooled with the pure forms; flagged
    "approximation" (treated as one component).
"""
from __future__ import annotations

import json
import math
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd
import requests

PUGVIEW = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON?heading={heading}"
PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
HEADINGS = {"vapour_pressure": "Vapor Pressure", "odour_threshold": "Odor Threshold", "descriptors": "Odor"}
DELAY_S = 0.3
MOLAR_VOLUME_L = 24.45  # ideal gas at 25 C, 1 atm: ppb = mg/m3 * 24.45 / MW * 1000

# ---------------------------------------------------------------------------
# Fetch with cache
# ---------------------------------------------------------------------------

def _get(url: str, session: requests.Session) -> dict | None:
    r = session.get(url, timeout=30)
    time.sleep(DELAY_S)
    if r.status_code == 404:
        return None
    r.raise_for_status()
    return r.json()


def fetch_heading(cid: int, heading: str, cache_dir: Path, session: requests.Session, refresh: bool = False) -> dict | None:
    """PUG-View record for one heading; cached as <cid>_<heading>.json ({"missing": true} if absent)."""
    path = Path(cache_dir) / f"{cid}_{heading.replace(' ', '_')}.json"
    if path.exists() and not refresh:
        data = json.loads(path.read_text())
    else:
        rec = _get(PUGVIEW.format(cid=cid, heading=quote(heading)), session)
        data = rec if rec is not None else {"missing": True}
        data["fetched_at"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(data))
    return None if data.get("missing") else data


def stereo_parent_cid(cid: int, cache_dir: Path, session: requests.Session, refresh: bool = False) -> int | None:
    """CID with the same connectivity and no stereo (InChIKey <block1>-UHFFFAOYSA-N), if different."""
    path = Path(cache_dir) / f"{cid}_parent.json"
    if path.exists() and not refresh:
        return json.loads(path.read_text()).get("parent")
    parent = None
    props = _get(f"{PUG}/compound/cid/{cid}/property/InChIKey/JSON", session)
    key = props["PropertyTable"]["Properties"][0]["InChIKey"] if props else ""
    if key and key.split("-")[1] != "UHFFFAOYSA":
        hit = _get(f"{PUG}/compound/inchikey/{key.split('-')[0]}-UHFFFAOYSA-N/cids/JSON", session)
        cids = (hit or {}).get("IdentifierList", {}).get("CID", [])
        parent = int(cids[0]) if cids else None
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"cid": cid, "inchikey": key, "parent": parent}))
    return parent


def stereo_form_cids(cid: int, cache_dir: Path, session: requests.Session, refresh: bool = False) -> list[int]:
    """Fully stereo-defined forms of a compound: same connectivity, one component, no isotope labels."""
    from .cas import structure_specificity

    path = Path(cache_dir) / f"{cid}_stereo_forms.json"
    if path.exists() and not refresh:
        return json.loads(path.read_text())["forms"]
    hit = _get(f"{PUG}/compound/fastidentity/cid/{cid}/cids/JSON?identity_type=same_connectivity", session)
    cids = [c for c in (hit or {}).get("IdentifierList", {}).get("CID", []) if c != cid]
    forms = []
    if cids:
        props = _get(f"{PUG}/compound/cid/{','.join(map(str, cids))}/property/SMILES/JSON", session)
        for p in (props or {}).get("PropertyTable", {}).get("Properties", []):
            smi = p.get("SMILES", "")
            isotopic = re.search(r"\[\d+[A-Z]|\[2H\]|\[3H\]", smi)
            if smi and not isotopic and structure_specificity(smi) == "exact_isomer":
                forms.append(int(p["CID"]))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"cid": cid, "forms": forms}))
    return forms


def extract_entries(record: dict, heading: str) -> list[dict]:
    """Every Information entry under `heading`, with text, source name and URL."""
    refs = {r["ReferenceNumber"]: r for r in record["Record"].get("Reference", [])}
    out = []

    def walk(sec):
        if sec.get("TOCHeading") == heading:
            for inf in sec.get("Information", []):
                v = inf.get("Value", {})
                text = " ".join(x.get("String", "") for x in v.get("StringWithMarkup", []))
                if not text and "Number" in v:
                    text = " ".join(str(n) for n in v["Number"]) + " " + v.get("Unit", "")
                ref = refs.get(inf.get("ReferenceNumber"), {})
                out.append({
                    "original_text": text.strip(),
                    "source": ref.get("SourceName", ""),
                    "source_url": ref.get("URL", ""),
                    "citation": " ".join(inf.get("Reference", []))[:300],
                })
        for s in sec.get("Section", []):
            walk(s)

    for s in record["Record"].get("Section", []):
        walk(s)
    return out

# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

NUM = r"(\d+(?:\.\d+)?(?:\s*[xX×]\s*10\s*(?:\^|E)?\s*[-−+]?\s*\d+|[eE][-+]?\d+)?)"
VP_UNITS = {"mmhg": 133.322, "torr": 133.322, "pa": 1.0, "kpa": 1000.0, "atm": 101325.0, "bar": 1e5, "mbar": 100.0, "hpa": 100.0}
VP_UNIT_RE = r"(mm\s*Hg|mmHg|torr|kPa|hPa|mbar|Pa|atm|bar)\b"
ESTIMATE_WORDS = ("extrapolat", "estimat", "calculat", "predict", "est)", "est.", "(est")


def to_float(text: str) -> float:
    t = text.replace("−", "-").replace(" ", "")
    m = re.fullmatch(r"([\d.]+)[xX×]10(?:\^|E)?([-+]?\d+)", t)
    if m:
        return float(m.group(1)) * 10 ** int(m.group(2))
    return float(t)


def parse_temperature_c(text: str) -> float | None:
    m = re.search(r"(-?\d+(?:\.\d+)?)\s*°?\s*(°C|°F|deg C|deg F|C\b|F\b|K\b)", text)
    if not m:
        return None
    v, u = float(m.group(1)), m.group(2).replace("deg ", "").replace("°", "").strip()
    return v if u == "C" else (v - 32) * 5 / 9 if u == "F" else v - 273.15


def is_estimate(text: str) -> bool:
    t = text.lower()
    return any(w in t for w in ESTIMATE_WORDS)


def parse_vapour_pressure(text: str) -> list[dict]:
    """All (value, unit, Pa, temperature) found in one entry; segments split on ';'."""
    out = []
    for seg in re.split(r";", text):
        # ICSC style: "Vapor pressure, kPa at 20 °C: 0.19"
        m = re.search(VP_UNIT_RE + r"\s*(?:at|@)\s*([^:]+):\s*" + NUM, seg, re.I)
        if m:
            unit, temp_txt, val = m.group(1), m.group(2), m.group(3)
        else:
            m = re.search(NUM + r"\s*\[?\s*" + VP_UNIT_RE, seg, re.I)
            if not m:
                continue
            val, unit, temp_txt = m.group(1), m.group(2), seg[m.end():]
        key = unit.lower().replace(" ", "")
        value = to_float(val)
        out.append({"value": value, "unit": unit, "value_converted": value * VP_UNITS[key], "unit_converted": "Pa",
                    "temperature_C": parse_temperature_c(temp_txt)})
    return out


TH_UNITS = r"(ppm|ppb|ppt|mg/m3|mg/m\^3|mg/cu m|ug/m3|µg/m3|ug/cu m|ug/L|µg/L|mg/L|ng/L)"


def parse_threshold(text: str, mw: float) -> list[dict]:
    """Odour thresholds in air converted to ppb (v/v). Water thresholds are parsed but marked medium=water."""
    medium = "water" if re.search(r"\bwater\b|aqueous", text, re.I) else "air"
    out = []
    for m in re.finditer(r"(?:~\s*)?" + NUM + r"\s*\[?\s*" + TH_UNITS, text, re.I):
        # skip numbers that belong to irritation / pungency thresholds, not odour
        if re.search(r"pungen|irritat", text[max(0, m.start() - 60):m.start()], re.I):
            continue
        value, unit = to_float(m.group(1)), m.group(2)
        u = unit.lower().replace("µ", "u").replace("^", "").replace("cu m", "m3")
        if u == "ppm":
            ppb = value * 1000
        elif u == "ppb":
            ppb = value
        elif u == "ppt":
            ppb = value / 1000
        elif u in ("mg/m3", "ug/l"):          # ug/L of air = mg/m3
            ppb = value * MOLAR_VOLUME_L / mw * 1000
        elif u in ("ug/m3", "ng/l"):
            ppb = value * MOLAR_VOLUME_L / mw
        elif u == "mg/l":                     # mg/L only meaningful in water here
            ppb, medium = value * MOLAR_VOLUME_L / mw * 1e6, "water"
        else:
            continue
        out.append({"value": value, "unit": unit, "value_converted": ppb, "unit_converted": "ppb",
                    "temperature_C": None, "medium": medium})
    return out


ODOUR_WORDS = {
    "citrus": "citrus", "lemon": "citrus", "orange": "citrus", "bergamot": "citrus", "lime": "citrus",
    "floral": "floral", "flowery": "floral", "flower": "floral", "lily": "floral", "rose": "floral",
    "jasmine": "jasmine", "lavender": "lavender", "fruity": "fruity", "fruit": "fruity", "peach": "fruity",
    "apple": "fruity", "pear": "fruity", "pineapple": "fruity", "sweet": "sweet", "woody": "woody", "wood": "woody",
    "musk": "musk", "musky": "musk", "green": "green", "spicy": "spicy", "balsamic": "balsamic", "balsam": "balsamic",
    "powdery": "powdery", "minty": "minty", "mint": "minty", "camphor": "camphoraceous", "camphoraceous": "camphoraceous",
    "herbal": "herbal", "herbaceous": "herbal", "fresh": "fresh", "amber": "amber", "earthy": "earthy", "mossy": "mossy",
    "moss": "mossy", "caramel": "caramel", "vanilla": "vanilla", "anise": "anise", "anisic": "anise", "almond": "almond",
    "coconut": "coconut", "waxy": "waxy", "fatty": "fatty", "terpenic": "terpenic", "turpentine": "terpenic",
    "pine": "pine", "honey": "honey", "leather": "leathery", "leathery": "leathery", "tobacco": "tobacco",
    "lactonic": "lactonic", "creamy": "creamy", "hay": "hay", "phenolic": "phenolic", "medicinal": "medicinal",
    "pungent": "pungent", "faint": "faint", "odorless": "odourless", "odourless": "odourless",
}


def odour_words(text: str) -> list[str]:
    """Distinct odour words in a free-text Odor entry, mapped to a small vocabulary, in order."""
    words = re.findall(r"[a-z]+", text.lower())
    return list(dict.fromkeys(ODOUR_WORDS[w] for w in words if w in ODOUR_WORDS))

# ---------------------------------------------------------------------------
# Evidence table
# ---------------------------------------------------------------------------

def build_evidence(identities: pd.DataFrame, cache_dir: Path, refresh: bool = False,
                   session: requests.Session | None = None) -> pd.DataFrame:
    """identities: ingredient_raw, pubchem_cid, identity_specificity, mw_g_mol."""
    session = session or requests.Session()
    session.headers.update({"User-Agent": "TemporalOlfactoryForecaster/0.1 (research prototype)"})
    rows = []
    for _, ing in identities.iterrows():
        cid = int(ing["pubchem_cid"])
        parent = stereo_parent_cid(cid, cache_dir, session, refresh)
        spec = ing.get("identity_specificity")
        forms = stereo_form_cids(cid, cache_dir, session, refresh) if spec == "unspecified" else []
        for prop, heading in HEADINGS.items():
            cids = [(cid, "own")]
            if prop == "vapour_pressure" and parent:
                cids.append((parent, "pooled: stereo-unspecified parent"))
            if prop != "vapour_pressure" and parent and spec == "exact_isomer":
                cids.append((parent, "parent (fallback only)"))
            if prop != "vapour_pressure":
                cids += [(f, "pooled: stereo form") for f in forms]
            for c, origin in cids:
                rec = fetch_heading(c, heading, cache_dir, session, refresh)
                if rec is None:
                    rows.append({"ingredient": ing["ingredient_raw"], "cid": c, "origin": origin, "property": prop,
                                 "heading_present": False, "parse_ok": False,
                                 "fetched_at": json.loads((Path(cache_dir) / f"{c}_{heading.replace(' ', '_')}.json").read_text()).get("fetched_at", "")})
                    continue
                for e in extract_entries(rec, heading):
                    base = {"ingredient": ing["ingredient_raw"], "cid": c, "origin": origin, "property": prop,
                            "heading_present": True, "source": e["source"], "source_url": e["source_url"],
                            "citation": e["citation"], "original_text": e["original_text"],
                            "measured_or_estimated": "estimated" if is_estimate(e["original_text"] + e["citation"]) else "measured",
                            "fetched_at": rec.get("fetched_at", "")}
                    if prop == "descriptors":
                        words = odour_words(e["original_text"])
                        rows.append({**base, "value": "; ".join(words), "parse_ok": bool(words)})
                        continue
                    parsed = (parse_vapour_pressure(e["original_text"]) if prop == "vapour_pressure"
                              else parse_threshold(e["original_text"], float(ing["mw_g_mol"])))
                    if not parsed:
                        rows.append({**base, "parse_ok": False})
                    for p in parsed:
                        rows.append({**base, **p, "parse_ok": True})
    cols = ["ingredient", "cid", "origin", "property", "heading_present", "value", "unit", "value_converted",
            "unit_converted", "temperature_C", "medium", "measured_or_estimated", "source", "source_url",
            "citation", "original_text", "fetched_at", "parse_ok"]
    return pd.DataFrame(rows).reindex(columns=cols)

# ---------------------------------------------------------------------------
# Selection rule
# ---------------------------------------------------------------------------

def _geo_mid(lo: float, hi: float) -> float:
    return math.sqrt(lo * hi)


def select_numeric(ev: pd.DataFrame) -> dict | None:
    """Prefer measured values at 20-30 C; else temperature-unstated; else nearest temperature.
    central = geometric midpoint of min and max, low = min, high = max."""
    ok = ev[ev["parse_ok"] == True].copy()  # noqa: E712
    ok = ok[pd.to_numeric(ok["value_converted"], errors="coerce") > 0]
    if "medium" in ok:
        ok = ok[ok["medium"].fillna("air") != "water"]
    if ok.empty:
        return None
    flags = []
    t = pd.to_numeric(ok["temperature_C"], errors="coerce")
    if ok["property"].iloc[0] == "vapour_pressure":
        band = ok[(t >= 20) & (t <= 30)]
        if band.empty:
            band = ok[t.isna()]
            if not band.empty:
                flags.append("temperature not stated")
        if band.empty:
            nearest = (t - 25).abs().min()
            band = ok[(t - 25).abs() == nearest]
            flags.append(f"nearest temperature only ({t[band.index].iloc[0]:.0f} C)")
        ok = band
    measured = ok[ok["measured_or_estimated"] == "measured"]
    if not measured.empty:
        ok = measured
    else:
        flags.append("estimated values only")
    v = ok["value_converted"].astype(float)
    if v.max() / v.min() > 100:
        flags.append(f"sources disagree >100x ({v.max() / v.min():.0f}x)")
    return {"central": _geo_mid(v.min(), v.max()), "low": v.min(), "high": v.max(), "n_values": len(v),
            "sources": "; ".join(sorted(set(ok["source"].fillna("")))), "flags": "; ".join(flags)}


def select_properties(evidence: pd.DataFrame, identities: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, ing in identities.iterrows():
        name, spec = ing["ingredient_raw"], ing.get("identity_specificity", "")
        ev = evidence[evidence["ingredient"] == name]
        has_stereo_parent = bool((ev["origin"] == "parent (fallback only)").any())
        base_flags = ["approximation: mixture treated as one component"] if spec == "mixture" else []
        # vapour pressure: own + pooled parent
        vp = ev[ev["property"] == "vapour_pressure"]
        sel = select_numeric(vp)
        pooled = (not vp[(vp["origin"] != "own") & (vp["parse_ok"] == True)].empty)  # noqa: E712
        rows.append(_row(name, "vapour_pressure", "Pa", sel, base_flags + (["pooled with stereo-unspecified parent"] if pooled else [])))
        # threshold: unspecified pools own + stereo forms; exact isomer and mixture own only,
        # exact isomer falls back to parent widened 10x
        th = ev[ev["property"] == "odour_threshold"]
        pool = th[th["origin"].isin(["own", "pooled: stereo form"])] if spec == "unspecified" else th[th["origin"] == "own"]
        sel = select_numeric(pool)
        flags = list(base_flags)
        if spec == "unspecified" and ((pool["origin"] == "pooled: stereo form") & (pool["parse_ok"] == True)).any():  # noqa: E712
            flags.append("pooled over unspecified record and stereo forms")
        if sel is None and spec == "exact_isomer" and has_stereo_parent:
            sel = select_numeric(th[th["origin"] != "own"])
            flags.append("isomer-specific odour data missing")
            if sel:
                sel = {**sel, "low": sel["low"] / 10, "high": sel["high"] * 10}
                flags.append("parent value used, range widened 10x each side")
        rows.append(_row(name, "odour_threshold", "ppb", sel, flags))
        # descriptors: own only, or own + stereo forms for unspecified
        origins = ["own", "pooled: stereo form"] if spec == "unspecified" else ["own"]
        de = ev[(ev["property"] == "descriptors") & ev["origin"].isin(origins) & (ev["parse_ok"] == True)]  # noqa: E712
        words, desc_flags = pool_descriptors(de)
        flags = list(base_flags) + desc_flags
        if not words and spec == "exact_isomer" and has_stereo_parent:
            flags.append("isomer-specific odour data missing")
        rows.append({"ingredient": name, "property": "descriptors", "value": "; ".join(words), "n_values": len(de),
                     "sources": "; ".join(sorted(set(de["source"].fillna("")))), "flags": "; ".join(flags)})
    return pd.DataFrame(rows)


def pool_descriptors(de: pd.DataFrame) -> tuple[list[str], list[str]]:
    """Distinct odour words over all rows; flag if the CIDs' main (first) words disagree."""
    words = list(dict.fromkeys(w for v in de["value"] for w in str(v).split("; ") if w))
    mains = {cid: str(g["value"].iloc[0]).split("; ")[0] for cid, g in de.groupby("cid", sort=False)}
    flags = []
    if len(set(mains.values())) > 1:
        detail = ", ".join(f"{c}: {m}" for c, m in mains.items())
        flags.append(f"forms disagree on main note - human check ({detail})")
    return words, flags


def _row(name, prop, unit, sel, flags):
    if sel is None:
        return {"ingredient": name, "property": prop, "unit": unit, "n_values": 0,
                "flags": "; ".join(flags + ["no parsable value in PubChem"])}
    sel = dict(sel)
    sel["flags"] = "; ".join(f for f in flags + [sel["flags"]] if f)
    return {"ingredient": name, "property": prop, "unit": unit, **sel}


def apply_overrides(auto: pd.DataFrame, overrides_file: Path, reviewer: str = "Adelene") -> pd.DataFrame:
    """Optional hand overrides: ingredient, property, central, low, high, value, note."""
    if not Path(overrides_file).exists():
        return auto
    ov = pd.read_csv(overrides_file, dtype=str).fillna("")
    out = auto.copy()
    for _, o in ov.iterrows():
        mask = (out["ingredient"] == o["ingredient"]) & (out["property"] == o["property"])
        new = {k: (float(o[k]) if k in ("central", "low", "high") and o[k] else o[k]) for k in ("central", "low", "high", "value") if k in o and o[k]}
        new.update({"sources": f"hand override ({reviewer})", "flags": o.get("note", "")})
        if mask.any():
            for k, v in new.items():
                out.loc[mask, k] = v
        else:
            out = pd.concat([out, pd.DataFrame([{"ingredient": o["ingredient"], "property": o["property"], **new}])])
    return out.reset_index(drop=True)

# ---------------------------------------------------------------------------
# RDKit: standardise structures, connectivity key, plausibility checks
# ---------------------------------------------------------------------------

def rdkit_checks(identities: pd.DataFrame, auto: pd.DataFrame) -> pd.DataFrame:
    """Standardised SMILES, connectivity key (InChIKey block 1), and simple plausibility flags. No prediction."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.*")
    chooser, uncharger = rdMolStandardize.LargestFragmentChooser(), rdMolStandardize.Uncharger()
    rows = []
    vp = auto[auto["property"] == "vapour_pressure"].set_index("ingredient")
    for _, ing in identities.iterrows():
        mol = Chem.MolFromSmiles(str(ing.get("smiles", "")))
        flags, std, key = [], "", ""
        if mol is None:
            flags.append("SMILES not parsable")
        else:
            mol = uncharger.uncharge(chooser.choose(mol))
            std, key = Chem.MolToSmiles(mol), Chem.MolToInchiKey(mol).split("-")[0]
            unassigned = [c for c in Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False) if c[1] == "?"]
            if unassigned and ing.get("identity_specificity") == "exact_isomer":
                flags.append(f"marked exact_isomer but {len(unassigned)} stereocentre(s) unassigned")
        mw = float(ing["mw_g_mol"])
        p = vp["central"].get(ing["ingredient_raw"], np.nan) if "central" in vp else np.nan
        if np.isfinite(p):
            if p > 1000 and mw > 200:
                flags.append("VP > 1000 Pa for MW > 200: implausibly volatile")
            if p < 1e-4 and mw < 150:
                flags.append("VP < 1e-4 Pa for MW < 150: implausibly involatile")
        rows.append({"ingredient": ing["ingredient_raw"], "standard_smiles": std, "connectivity_key": key,
                     "rdkit_flags": "; ".join(flags)})
    out = pd.DataFrame(rows)
    shared = out[out.duplicated("connectivity_key", keep=False) & (out["connectivity_key"] != "")]
    for k, g in shared.groupby("connectivity_key"):
        out.loc[g.index, "rdkit_flags"] = out.loc[g.index, "rdkit_flags"].str.cat(
            [f"same connectivity as {', '.join(n for n in g['ingredient'] if n != i)}" for i in g["ingredient"]], sep="; ").str.strip("; ")
    return out

# ---------------------------------------------------------------------------
# Comparison with the curated table
# ---------------------------------------------------------------------------

def compare(identities: pd.DataFrame, auto: pd.DataFrame, curated: pd.DataFrame, checks: pd.DataFrame) -> pd.DataFrame:
    cur = curated.set_index(curated["pubchem_cid"].astype(str))
    a = auto.set_index(["ingredient", "property"])
    ch = checks.set_index("ingredient")
    rows = []
    for _, ing in identities.iterrows():
        n, c = ing["ingredient_raw"], cur.loc[str(ing["pubchem_cid"])]
        row = {"ingredient": n, "pubchem_cid": ing["pubchem_cid"], "identity_specificity": ing.get("identity_specificity", "")}
        for prop, col, short in (("vapour_pressure", "vp_pa", "vp"), ("odour_threshold", "odt_ppb", "odt")):
            cc = float(c[f"{col}_25c" if short == "vp" else col]) if str(c[f"{col}_25c" if short == "vp" else col]) not in ("", "nan") else np.nan
            row[f"{short}_curated"] = cc
            row[f"{short}_curated_low"] = pd.to_numeric(c[f"{col}_low"], errors="coerce")
            row[f"{short}_curated_high"] = pd.to_numeric(c[f"{col}_high"], errors="coerce")
            r = a.loc[(n, prop)] if (n, prop) in a.index else None
            auto_c = float(r["central"]) if r is not None and pd.notna(r.get("central")) else np.nan
            row[f"{short}_auto"] = auto_c
            row[f"{short}_auto_low"] = r.get("low") if r is not None else np.nan
            row[f"{short}_auto_high"] = r.get("high") if r is not None else np.nan
            row[f"{short}_auto_n"] = r.get("n_values") if r is not None else 0
            row[f"{short}_ratio_auto_over_curated"] = auto_c / cc if np.isfinite(auto_c) and np.isfinite(cc) and cc > 0 else np.nan
            row[f"{short}_flags"] = r.get("flags") if r is not None else ""
        cd = [w.strip() for w in str(c["descriptors"]).split(";") if w.strip()]
        ad = str(a.loc[(n, "descriptors"), "value"]) if (n, "descriptors") in a.index else ""
        ad = [w for w in ad.split("; ") if w and w != "nan"]
        row.update({"descriptors_curated": "; ".join(cd), "descriptors_auto": "; ".join(ad),
                    "descriptors_overlap": "; ".join(w for w in cd if w in ad),
                    "main_descriptor_found": bool(cd) and cd[0] in ad,
                    "rdkit_flags": ch["rdkit_flags"].get(n, "")})
        rows.append(row)
    return pd.DataFrame(rows)
