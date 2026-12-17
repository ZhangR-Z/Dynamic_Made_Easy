"""Small, immutable fixed-snapshot catalogue; no network during web use."""
import hashlib
import json
import re
from functools import lru_cache
from pathlib import Path
from urllib.parse import quote
from ..common import normalize_asymmetric_errors

DATA = Path(__file__).resolve().parents[2]/"reference_data/gc_dwarf"
GC_SOURCES = {
    "VB21":("Vasiliev & Baumgardt (2021), MNRAS 505, 5978","2021MNRAS.505.5978V"),
    "LI22":("Libralato et al. (2022), ApJ 934, 150","2022ApJ...934..150L"),
    "W15":("Watkins et al. (2015), ApJ 803, 29","2015ApJ...803...29W"),
    "C21":("Cohen et al. (2021), AJ 161, 41","2021AJ....161...41C"),
    "H21":("Häberle et al. (2021), MNRAS 503, 1490","2021MNRAS.503.1490H"),
    "F13":("Feldmeier et al. (2013), A&A 554, A63","2013A&A...554A..63F"),
    "L13":("Lützgendorf et al. (2013), A&A 552, A49","2013A&A...552A..49L"),
    "L15":("Lützgendorf et al. (2015), A&A 581, A1","2015A&A...581A...1L"),
    "K18":("Kamann et al. (2018), MNRAS 473, 5591","2018MNRAS.473.5591K"),
    "D21":("Dalessandro et al. (2021), MNRAS 506, 813","2021MNRAS.506..813D"),
    "C22":("Carvajal et al. (2022), MNRAS 513, 3993","2022MNRAS.513.3993C"),
    "G22":("Gran et al. (2022), MNRAS 509, 4962","2022MNRAS.509.4962G"),
    "P22":("del Pino et al. (2022), ApJ 933, 76","2022ApJ...933...76D"),
    "T22":("Taheri et al. (2022), Gemini/GeMS；T22（数据库所列卷页需进一步核对）",None),
    "RV":("Baumgardt (2017), MNRAS 464, 2174；Baumgardt & Hilker (2018), MNRAS 478, 1520 + updates",None),
    "BH18":("Baumgardt & Hilker (2018), MNRAS 478, 1520 + updates","2018MNRAS.478.1520B"),
}


def reference_links(reference):
    """Keep the original source code; never replace it with an invented paper."""
    reference = reference or ""
    if reference in GC_SOURCES:
        label, bibcode = GC_SOURCES[reference]
        return [dict(reference=label, code=reference, url="https://ui.adsabs.harvard.edu/abs/"+bibcode if bibcode else
                     "https://people.smp.uq.edu.au/HolgerBaumgardt/globular/veldis.html")]
    bibcodes = re.findall(r"\d{4}[A-Za-z&.]{5}[0-9.]{4}[A-Za-z.0-9][0-9.]{4}[A-Za-z]", reference)
    return [dict(reference=reference, code=b, url="https://ui.adsabs.harvard.edu/abs/"+quote(b, safe=".&")) for b in bibcodes]


@lru_cache(maxsize=1)
def load_catalogue():
    raw = (DATA/"catalogue.json").read_bytes()
    cat = normalize_asymmetric_errors(json.loads(raw))
    cat["version"] = hashlib.sha256(raw).hexdigest()
    grouped = {o["id"]:[] for o in cat["objects"] if o["kind"]=="gc"}
    for row in cat["profiles"]:
        row["references"] = reference_links(row["src"])
        grouped[row["id"]].append(row)
    cat["profiles_by_id"] = grouped
    return cat


def extensions():
    return {"published_members":dict(implemented=False, scope="independent_identity_crossmatch"),
            "M31_M33":dict(implemented=False, scope="external_galaxies")}
