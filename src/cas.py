"""CAS registry numbers: detection, checksum validation, and how specific a structure is.

A BOM row gives either an ingredient name or a CAS number (never both).

Checksum: CAS numbers look like NNNNNNN-NN-R. R is the check digit: take the
other digits from right to left, multiply them by 1, 2, 3, ..., sum, and take
the sum mod 10. Example 7732-18-5 (water): 8*1 + 1*2 + 2*3 + 3*4 + 7*5 + 7*6 = 105
-> 5. A wrong check digit almost always means a typo, so the number is not
looked up.

Specificity: a valid CAS does not always mean one exact molecule. It can name a
racemate or a substance with unspecified stereochemistry (138-86-3, limonene),
one enantiomer (5989-27-5, (R)-limonene), or a mixture (25265-71-8, DPG isomer
mixture). PubChem's structure for the CAS is graded:
  exact_isomer   every stereocentre and stereo double bond is defined (or there are none)
  unspecified    at least one is undefined
  mixture        more than one component ('.' in the SMILES)
"""
from __future__ import annotations

import re

CAS_PATTERN = re.compile(r"^\d{2,7}-\d{2}-\d$")

INVALID_CAS_STATUS = "invalid_cas_checksum"
INVALID_CAS_NOTE = "invalid CAS checksum (likely typo); not looked up"
NOT_FOUND_NOTE = ("valid CAS format, not found in PubChem (may be a natural extract or blend with no single "
                  "structure, or a deleted/replaced number)")
NO_SINGLE_IDENTITY_NOTE = "no single identity - human must choose representative molecule"


def is_cas(text) -> bool:
    """True if text (after trimming) has the CAS number shape."""
    return bool(CAS_PATTERN.match(str(text).strip()))


def cas_checksum_ok(cas: str) -> bool:
    """True if the check digit matches. Assumes is_cas(cas)."""
    digits = str(cas).strip().replace("-", "")
    body, check = digits[:-1], int(digits[-1])
    total = sum(int(d) * i for i, d in enumerate(reversed(body), start=1))
    return total % 10 == check


def structure_specificity(smiles: str | None) -> str:
    """exact_isomer / unspecified / mixture from a SMILES; "" if there is no usable structure."""
    if not smiles or not isinstance(smiles, str):
        return ""
    if "." in smiles:
        return "mixture"
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    stereo = Chem.FindPotentialStereo(mol)
    undefined = [s for s in stereo if s.specified != Chem.StereoSpecified.Specified]
    return "unspecified" if undefined else "exact_isomer"
