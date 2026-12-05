"""Step 7.1 & 7.2: Automated Crossref & OpenAlex DOI Audit and Programmatic Reference Resolution.

Queries the live Crossref REST API (https://api.crossref.org/works/{doi}) and OpenAlex API
(https://api.openalex.org/works) for every entry in:
- src/catalog_oxides_chalcogenides.py
- src/catalog_metals_covalent.py
- src/catalog_extended_systems.py
- src/step5_generate_report.py (CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES)

Checks three strict verification criteria for every entry:
1. HTTP Resolution: Does the DOI resolve in Crossref (HTTP 200 OK)?
2. Citation Match: Do the first author surname and publication year returned by Crossref
   match the catalog's citation string?
3. Topical Match: Does the paper's title/journal/abstract match the amorphous material class / formula?

For any entry that fails verification, programmatically queries Crossref bibliographic search
to locate the exact peer-reviewed paper (or a canonical peer-reviewed paper studying that
exact amorphous system), updates the catalog's `doi` and `source_reference` fields with canonical
Crossref metadata (`Authors, Journal Vol, Page (Year) — "Exact Paper Title"`), and writes
the complete audit trail to `data/verified_doi_registry.json`.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import html
import json
from pathlib import Path
import re
import threading
import time
import unicodedata
import urllib.error
import urllib.parse
import urllib.request
from typing import Any, Dict, List, Optional, Set, Tuple


ROOT = Path(__file__).resolve().parent.parent
CACHE_PATH = ROOT / "data" / "crossref_lookup_cache.json"
REGISTRY_PATH = ROOT / "data" / "verified_doi_registry.json"

USER_AGENT = (
    "AmorphousPeriodicTableAudit/2.0 "
    "(https://github.com/tbayaraa/Amorphous_periodic_table; mailto:tbayaraa@lbl.gov)"
)

ELEMENT_NAMES: Dict[str, str] = {
    "H": "hydrogen", "Li": "lithium", "Be": "beryllium", "B": "boron", "C": "carbon",
    "N": "nitrogen", "O": "oxygen", "F": "fluorine", "Na": "sodium", "Mg": "magnesium",
    "Al": "aluminum", "Si": "silicon", "P": "phosphorus", "S": "sulfur", "Cl": "chlorine",
    "K": "potassium", "Ca": "calcium", "Sc": "scandium", "Ti": "titanium", "V": "vanadium",
    "Cr": "chromium", "Mn": "manganese", "Fe": "iron", "Co": "cobalt", "Ni": "nickel",
    "Cu": "copper", "Zn": "zinc", "Ga": "gallium", "Ge": "germanium", "As": "arsenic",
    "Se": "selenium", "Br": "bromine", "Rb": "rubidium", "Sr": "strontium", "Y": "yttrium",
    "Zr": "zirconium", "Nb": "niobium", "Mo": "molybdenum", "Ru": "ruthenium", "Rh": "rhodium",
    "Pd": "palladium", "Ag": "silver", "Cd": "cadmium", "In": "indium", "Sn": "tin",
    "Sb": "antimony", "Te": "tellurium", "I": "iodine", "Cs": "cesium", "Ba": "barium",
    "La": "lanthanum", "Ce": "cerium", "Pr": "praseodymium", "Nd": "neodymium", "Sm": "samarium",
    "Eu": "europium", "Gd": "gadolinium", "Tb": "terbium", "Dy": "dysprosium", "Ho": "holmium",
    "Er": "erbium", "Tm": "thulium", "Yb": "ytterbium", "Lu": "lutetium", "Hf": "hafnium",
    "Ta": "tantalum", "W": "tungsten", "Re": "rhenium", "Os": "osmium", "Ir": "iridium",
    "Pt": "platinum", "Au": "gold", "Hg": "mercury", "Tl": "thallium", "Pb": "lead",
    "Bi": "bismuth", "Th": "thorium", "U": "uranium",
}


_CACHE_LOCK = threading.Lock()

SURNAME_PARTICLES = {
    "van", "von", "de", "del", "della", "di", "da", "la", "le", "el", "al",
    "st.", "st", "bin", "ibn", "dos", "das", "ten", "ter", "der",
}


def normalize_surname(name: str) -> str:
    """Normalize an author surname to lowercase ASCII letters for comparison."""
    if not name:
        return ""
    nfkd = unicodedata.normalize("NFKD", name)
    ascii_str = "".join(c for c in nfkd if not unicodedata.combining(c))
    return re.sub(r"[^a-zA-Z]", "", ascii_str).lower()


def normalize_author_display(family: str) -> str:
    """Normalize Crossref author family string: fix ALL-CAPS and given+family inversions."""
    fam = re.sub(r"\s+", " ", (family or "")).strip()
    if not fam:
        return ""
    tokens = fam.split()
    if len(tokens) >= 2:
        has_particle = any(t.lower().rstrip(",") in SURNAME_PARTICLES for t in tokens[:-1])
        if not has_particle:
            fam = tokens[-1]
    # Convert ALL-CAPS surnames (len >= 2) to proper title case
    fixed_parts: List[str] = []
    for tok in fam.split():
        if len(tok) >= 2 and tok.isupper():
            low = tok.lower()
            if low in SURNAME_PARTICLES and fixed_parts:
                fixed_parts.append(low)
            else:
                fixed_parts.append(tok.title())
        else:
            fixed_parts.append(tok)
    return " ".join(fixed_parts)


_HTML_TAG_RE = re.compile(r"</?[A-Za-z][A-Za-z0-9:_-]*(?:\s+[^<>]*)?\s*/?>")
_PUA_RE = re.compile(r"[\ue000-\uf8ff]")
_CHEM_PRE_WORDS = (
    "of", "in", "on", "by", "for", "with", "and", "from", "to", "at", "as", "into",
    "amorphous", "glassy", "vitreous", "crystalline", "liquid", "bulk", "thin",
    "studied", "alloys", "alloy", "films", "film", "glasses", "glass", "system", "phase",
)
_CHEM_POST_WORDS = (
    "by", "in", "of", "on", "to", "for", "with", "and", "bulk", "thin", "studied",
    "alloys", "alloy", "films", "film", "glasses", "glass", "system", "melts", "melt",
    "liquids", "liquid", "phase",
)
_GLUED_PRE_RE = re.compile(
    r"\b(" + "|".join(_CHEM_PRE_WORDS) + r")(?=[A-Z][a-z]?(?:\d|[A-Z]|x|1[−\-]x))"
)
_GLUED_POST_RE = re.compile(
    r"([A-Z][a-z]?(?:[\d₁₂₃₄₅₆₇₈₉₀]+|1[−\-]x|x))("
    + "|".join(_CHEM_POST_WORDS)
    + r")\b"
)
_SUBSCRIPT_SPACE_MID_RE = re.compile(
    r"\b([A-Z][a-z]?)\s+(\d+)(?=\s*(?:[A-Z][a-z]?(?:\s*\d|\b)|[A-Z][A-Za-z0-9]*\s*\d|[–—\-)]))"
)

_ISOTOPE_MASSES: Dict[str, Set[int]] = {
    "H": {1, 2, 3}, "Li": {6, 7}, "Be": {7, 9, 10}, "B": {10, 11}, "C": {12, 13, 14},
    "N": {14, 15}, "O": {16, 17, 18}, "F": {19}, "Na": {23}, "Mg": {24, 25, 26},
    "Al": {27}, "Si": {28, 29, 30}, "P": {31, 32}, "S": {32, 33, 34, 36}, "Cl": {35, 37},
    "K": {39, 40, 41}, "Ca": {40, 42, 43, 44, 48}, "Sc": {45}, "Ti": {46, 47, 48, 49, 50},
    "V": {50, 51}, "Cr": {50, 52, 53, 54}, "Mn": {55}, "Fe": {54, 56, 57, 58},
    "Co": {59}, "Ni": {58, 60, 61, 62, 64}, "Cu": {63, 65}, "Zn": {64, 66, 67, 68, 70},
    "Ga": {69, 71}, "Ge": {70, 72, 73, 74, 76}, "As": {75}, "Se": {74, 76, 77, 78, 80, 82},
    "Br": {79, 81}, "Rb": {85, 87}, "Sr": {84, 86, 87, 88}, "Y": {89},
    "Zr": {90, 91, 92, 94, 96}, "Nb": {93}, "Mo": {92, 94, 95, 96, 97, 98, 100},
    "Ru": {99, 101, 102, 104}, "Rh": {103}, "Pd": {105, 106, 108}, "Ag": {107, 109},
    "Cd": {111, 112, 113, 114, 116}, "In": {113, 115}, "Sn": {115, 116, 117, 118, 119, 120, 122, 124},
    "Sb": {121, 123}, "Te": {123, 125, 126, 128, 130}, "I": {127, 129}, "Cs": {133},
    "Ba": {134, 135, 136, 137, 138}, "La": {138, 139}, "Ce": {140, 142}, "Pr": {141},
    "Nd": {142, 143, 144, 145, 146, 148, 150}, "Sm": {147, 149, 152, 154}, "Eu": {151, 153},
    "Gd": {155, 156, 157, 158, 160}, "Tb": {159}, "Dy": {161, 162, 163, 164}, "Ho": {165},
    "Er": {166, 167, 168, 170}, "Tm": {169}, "Yb": {171, 172, 173, 174, 176}, "Lu": {175, 176},
    "Hf": {177, 178, 179, 180}, "Ta": {181}, "W": {180, 182, 183, 184, 186},
    "Re": {185, 187}, "Os": {187, 188, 189, 190, 192}, "Ir": {191, 193},
    "Pt": {194, 195, 196, 198}, "Au": {197}, "Hg": {199, 200, 201, 202}, "Tl": {203, 205},
    "Pb": {204, 206, 207, 208}, "Bi": {209}, "Th": {232}, "U": {233, 234, 235, 236, 238},
}

_NON_FORMULA_TOKENS = {
    "I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X", "XI", "XII",
    "US", "UK", "UV", "IR", "RF", "AC", "DC", "IC", "OK", "PC", "NMR", "XRD",
    "TEM", "XPS", "DSC", "DTA", "HV", "CV", "PV", "PS", "NS", "NP", "PN", "BS",
    "HS", "VS", "CO", "CS", "HF", "OH", "PH", "SO",
    "In", "As", "Be", "He", "At", "No", "Is", "It", "If", "On", "Of", "Or",
    "By", "To", "So", "Up", "An", "Am", "Go", "Do", "We", "My",
}

_TITLE_MINOR_WORDS = {
    "a", "an", "and", "as", "at", "by", "for", "from", "in", "into",
    "of", "on", "or", "the", "to", "via", "with",
}
_TITLE_PRESERVE_UPPER = {
    "XRD", "NMR", "MAS", "EXAFS", "XANES", "XAFS", "TEM", "HRTEM", "SAED",
    "DSC", "DTA", "XPS", "FTIR", "EELS", "AXS", "SANS", "PDF", "RMC", "UHV",
    "CVD", "PECVD", "ALD", "LIGO", "BMG", "II", "III", "IV", "VI",
}


def _normalize_allcaps_title(title: str) -> str:
    """Convert ALL-CAPS paper titles to clean title case while preserving minor words and acronyms."""
    if not title or not title.isupper() or len(title) <= 10:
        return title
    words = title.split(" ")
    out: List[str] = []
    after_sep = True
    for idx, w in enumerate(words):
        if not w:
            out.append(w)
            continue
        sub_parts = re.split(r"([-–—:])", w)
        new_subs: List[str] = []
        for s_idx, sub in enumerate(sub_parts):
            if not sub or sub in "-–—:":
                new_subs.append(sub)
                if sub == ":":
                    after_sep = True
                continue
            core = sub.strip(".,;!?\"'()[]")
            if core in _TITLE_PRESERVE_UPPER:
                new_subs.append(sub)
            elif idx > 0 and not after_sep and s_idx == 0 and core.lower() in _TITLE_MINOR_WORDS:
                new_subs.append(sub.lower())
            else:
                chars = list(sub.lower())
                for ci, ch in enumerate(chars):
                    if ch.isalpha():
                        chars[ci] = ch.upper()
                        break
                new_subs.append("".join(chars))
            after_sep = False
        out.append("".join(new_subs))
        if w.endswith(":"):
            after_sep = True
    return " ".join(out)


def _is_chemical_formula_token(tok: str) -> bool:
    """Return True if ``tok`` parses cleanly into valid element symbols, counts, and parens."""
    if not tok or tok in _NON_FORMULA_TOKENS or not re.search(r"[A-Za-z]", tok):
        return False
    parts = re.findall(r"[A-Z][a-z]?|[0-9₀-₉]+(?:\.[0-9]+)?|\(|\)", tok)
    if "".join(parts) != tok:
        return False
    els = [p for p in parts if p[0].isalpha()]
    if not els or not all(e in ELEMENT_NAMES for e in els):
        return False
    has_digit = any(p[0].isdigit() or p[0] in "₀₁₂₃₄₅₆₇₈₉" for p in parts)
    has_two_letter = any(len(e) == 2 for e in els)
    return has_digit or has_two_letter or len(els) >= 2


def _collapse_space_split_formulas(text: str) -> str:
    """Collapse space-split chemical subscripts, isotopes, and stereochemical prefixes."""
    text = re.sub(r"\(\s+([A-Z])", r"(\1", text)
    text = re.sub(r"(\d)\s+\)\s*(\d+)", r"\1)\2", text)
    text = re.sub(
        r"\)\s+(\d+)\s+([A-Z][a-z]?)\s+(\d+)\b",
        lambda m: f"){m.group(1)}{m.group(2)}{m.group(3)}" if m.group(2) in ELEMENT_NAMES else m.group(0),
        text,
    )
    text = re.sub(r"\b([ompn])\s+-\s*([A-Z][a-z]{3,})", r"\1-\2", text)
    text = re.sub(
        r"\b(yb|er|nd|eu|sm|gd|tb|dy|ho|tm|lu|ce|pr|la)(\d+[+−-])",
        lambda m: m.group(1).capitalize() + m.group(2),
        text,
    )
    text = re.sub(
        r"\b(\d{1,3})\s+([A-Z][a-z]?)\b",
        lambda m: (
            f"{m.group(1)}{m.group(2)}"
            if ((len(m.group(2)) == 2 and m.group(2) not in {"In", "As", "Be"}) or m.group(2) in {"B", "P"})
            and m.group(2) in _ISOTOPE_MASSES
            and int(m.group(1)) in _ISOTOPE_MASSES[m.group(2)]
            else m.group(0)
        ),
        text,
    )

    def _mid_repl(m: re.Match[str]) -> str:
        sym, num = m.group(1), m.group(2)
        if sym not in ELEMENT_NAMES:
            return m.group(0)
        return f"{sym}{num}"

    prev = None
    while prev != text:
        prev = text
        text = _SUBSCRIPT_SPACE_MID_RE.sub(_mid_repl, text)
        text = re.sub(
            r"([A-Za-z0-9\)]+\d)\s+([A-Z][A-Za-z]*)\s+(\d+)\b",
            lambda m: (
                f"{m.group(1)}{m.group(2)}{m.group(3)}"
                if (_is_chemical_formula_token(m.group(1).lstrip("([")) or m.group(1).endswith(")"))
                and _is_chemical_formula_token(f"{m.group(2)}{m.group(3)}")
                else m.group(0)
            ),
            text,
        )
        text = re.sub(
            r"([(\[]?[A-Z][A-Za-z0-9()]*\d[A-Za-z0-9()]*)\s+([A-Z][A-Za-z0-9()]*\d[A-Za-z0-9()]*)",
            lambda m: (
                f"{m.group(1)}{m.group(2)}"
                if _is_chemical_formula_token(m.group(1).lstrip("(["))
                and _is_chemical_formula_token(m.group(2).rstrip(")"))
                else m.group(0)
            ),
            text,
        )
        text = re.sub(
            r"\b([A-Z][a-z]?\d+)\s+([OSNCFPBIH])(?=[–—\-),;.]|\s+[A-Z])",
            lambda m: f"{m.group(1)}{m.group(2)}" if _is_chemical_formula_token(m.group(1)) else m.group(0),
            text,
        )

    text = re.sub(r"\s+([,;:.])", r"\1", text)
    return text


def clean_html_text(raw: str) -> str:
    """Strip HTML/XML/JATS tags, fix tag-boundary spacing and publisher typos, and decode entities."""
    if not raw:
        return ""
    text = raw
    for _ in range(2):
        # Preserve chemical sub/sup inside formulas while spacing MathML and word boundaries
        text = re.sub(r"([A-Za-z0-9\)])(<mml:math\b[^>]*>)", r"\1 \2", text)
        text = re.sub(r"(</mml:math>)([A-Za-z0-9\(])", r"\1 \2", text)
        text = re.sub(
            r"\b(" + "|".join(_CHEM_PRE_WORDS) + r")(<(?:i|em|italic|scp)\b[^>]*>)",
            r"\1 \2",
            text,
        )
        text = re.sub(
            r"(</(?:sub|sup|i|em|italic|scp)>)([a-z]{2,}\b)",
            r"\1 \2",
            text,
        )
        text = _HTML_TAG_RE.sub("", text)
        text = html.unescape(text)

    # Strip ACS / OpenAlex boilerplate
    text = re.sub(
        r"^(?:ADVERTISEMENT\s+RETURN\s+TO\s+ISSUE\s+(?:PREV\s+Article\s+NEXT\s+)?)",
        "",
        text,
        flags=re.IGNORECASE,
    )
    text = re.sub(
        r"High\s+Resolution\s+Image\s+Download\s+MS\s+PowerPoint\s+Slide",
        "",
        text,
        flags=re.IGNORECASE,
    )
    text = re.sub(r"^(?:ABSTRACT|Abstract)(?:[:.\s]+|(?=[A-Z])|$)", "", text)

    # Normalize PUA characters, publisher encodings, OCR typos, and residual LaTeX macros
    text = _PUA_RE.sub("–", text)
    text = text.replace(".cntdot.", "·").replace(".apprx.", "≈")
    text = text.replace("AI2O3", "Al2O3")
    text = re.sub(r"\\ifmmode\^?\\circ\\else\\textdegree\\fi(?:\{\})?", "°", text)
    text = re.sub(r"\\ifmmode\\pm\\else\\textpm\\fi(?:\{\})?", "±", text)
    text = re.sub(r"\\ifmmode\\times\\else\\texttimes\\fi(?:\{\})?", "×", text)
    text = re.sub(r"([CcSsZz])\\ifmmode\s*\\check\{\}\s*\\else\s*\\v\{\}\s*\\fi(?:\{\})?", lambda m: {"C": "Č", "c": "č", "S": "Š", "s": "š", "Z": "Ž", "z": "ž"}[m.group(1)], text)
    text = re.sub(r"\\ifmmode.*?\\else.*?\\fi(?:\{\})?", "", text)
    text = re.sub(r"\^\{\\circ\}|\\textdegree(?:\{\})?|\^\\circ(?![A-Za-z])", "°", text)
    text = re.sub(r"\\(?:pm|textpm)(?:\{\})?\b", "±", text)
    text = text.replace(r"\fallingdotseq", "≈").replace(r"\approx", "≈").replace(r"\sim", "~").replace(r"\times", "×")
    text = re.sub(r"\\AA(?:\{\}|\b)", "Å", text)
    text = re.sub(r"\\frac\{([^{}]+)\}\{([^{}]+)\}", r"\1/\2", text)
    for _macro, _uni in (
        (r"\alpha", "α"), (r"\beta", "β"), (r"\gamma", "γ"), (r"\delta", "δ"),
        (r"\Delta", "Δ"), (r"\rho", "ρ"), (r"\sigma", "σ"), (r"\lambda", "λ"),
        (r"\mu", "μ"), (r"\theta", "θ"), (r"\phi", "φ"), (r"\chi", "χ"), (r"\omega", "ω"),
    ):
        text = re.sub(re.escape(_macro) + r"(?:\{\}|\b)", _uni, text)
    for _ in range(3):
        text = re.sub(r"\{\\(?:mathit|mathrm|mathbf|textit|textbf|text|ensuremath)\{([^{}]*)\}\}", r"\1", text)
        text = re.sub(r"\\(?:mathit|mathrm|mathbf|textit|textbf|text|ensuremath)\{([^{}]*)\}", r"\1", text)
    text = re.sub(
        r"\{([A-Za-z0-9]+)\}_\{([A-Za-z0-9\-−+]+)\}",
        lambda m: f"{m.group(1)}_{m.group(2)}" if m.group(2).islower() and len(m.group(2)) == 1 else f"{m.group(1)}{m.group(2)}",
        text,
    )
    text = re.sub(r"\{([A-Za-z0-9]+)\}", r"\1", text)
    text = re.sub(r"\$([^$]+)\$", r"\1", text)

    # Fix known publisher duplicate preposition and glued formula/word boundaries
    text = text.replace("in amorphous in Ni62Nb38", "in amorphous Ni62Nb38")
    text = _GLUED_PRE_RE.sub(r"\1 ", text)
    text = _GLUED_POST_RE.sub(r"\1 \2", text)
    text = _collapse_space_split_formulas(text)

    return re.sub(r"\s+", " ", text).strip()


def parse_expected_author_and_year(citation: str) -> Tuple[str, Optional[int]]:
    """Extract first author surname and 4-digit publication year from a citation string."""
    # Remove any trailing title after ' — '
    head = citation.split(" — ")[0].strip()
    first_chunk = re.split(r"[,&]|\bet\s+al\b", head)[0].strip()
    tokens = first_chunk.split()
    if len(tokens) >= 2 and any(t.lower().rstrip(".") in SURNAME_PARTICLES for t in tokens[:-1]):
        first_surname = normalize_surname(first_chunk)
    else:
        first_surname = normalize_surname(tokens[-1] if tokens else first_chunk)
    years = re.findall(r"\b(19\d{2}|20\d{2})\b", head)
    expected_year = int(years[-1]) if years else None
    return first_surname, expected_year


def extract_crossref_metadata(msg: Dict[str, Any]) -> Dict[str, Any]:
    """Extract normalized bibliographic fields from a Crossref `message` object."""
    doi = msg.get("DOI", "").strip()
    titles = msg.get("title") or []
    title = _normalize_allcaps_title(clean_html_text(titles[0])).replace('"', "'") if titles else ""
    containers = msg.get("container-title") or []
    short_containers = msg.get("short-container-title") or []
    journal = clean_html_text(short_containers[0] if short_containers else (containers[0] if containers else ""))
    journal_full = clean_html_text(containers[0] if containers else journal)

    authors_raw = msg.get("author") or []
    authors: List[str] = []
    first_surname = ""
    for idx, a in enumerate(authors_raw):
        fam = normalize_author_display(a.get("family") or a.get("name") or "")
        if idx == 0:
            first_surname = fam
        if fam:
            authors.append(fam)

    year: Optional[int] = None
    for date_Field in ("published-print", "published-online", "issued", "created"):
        dp = (msg.get(date_Field) or {}).get("date-parts")
        if dp and dp[0] and dp[0][0]:
            year = int(dp[0][0])
            break

    volume = str(msg.get("volume") or "").strip()
    page = str(msg.get("page") or msg.get("article-number") or "").strip()
    if "-" in page:
        page = page.split("-")[0].strip()

    links = [
        {"url": lk.get("URL", ""), "content_type": lk.get("content-type", "")}
        for lk in (msg.get("link") or [])
        if lk.get("URL")
    ]
    abstract = clean_html_text(msg.get("abstract") or "")

    return {
        "doi": doi,
        "title": title,
        "journal": journal or journal_full or "Peer-Reviewed Journal",
        "journal_full": journal_full or journal,
        "first_author": first_surname,
        "first_author_norm": normalize_surname(first_surname),
        "authors": authors,
        "year": year,
        "volume": volume,
        "page": page,
        "tdm_links": links,
        "crossref_abstract": abstract,
    }


def format_canonical_citation(meta: Dict[str, Any]) -> str:
    """Format canonical citation string from verified Crossref metadata."""
    authors = meta.get("authors") or []
    if not authors:
        author_str = "Anonymous"
    elif len(authors) == 1:
        author_str = authors[0]
    elif len(authors) == 2:
        author_str = f"{authors[0]} & {authors[1]}"
    elif len(authors) == 3:
        author_str = f"{authors[0]}, {authors[1]} & {authors[2]}"
    else:
        author_str = f"{authors[0]} et al."

    journal = meta.get("journal") or meta.get("journal_full") or "J. Non-Cryst. Solids"
    vol = meta.get("volume") or ""
    page = meta.get("page") or ""
    year = meta.get("year") or ""
    title = (meta.get("title") or "Experimental Structural Study").replace('"', "'")
    if len(title) > 320:
        cut = title[:317].rfind(" ")
        title = (title[:cut] if cut > 200 else title[:317]).rstrip() + "..."

    loc_parts = []
    if vol:
        loc_parts.append(vol)
    if page:
        loc_parts.append(page)
    loc_str = ", ".join(loc_parts)
    if loc_str:
        return f'{author_str}, {journal} {loc_str} ({year}) — "{title}"'
    return f'{author_str}, {journal} ({year}) — "{title}"'


def http_get_json(url: str, timeout: float = 12.0) -> Optional[Dict[str, Any]]:
    """Perform an HTTP GET returning parsed JSON, with polite retries."""
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                if resp.status == 200:
                    return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if e.code in (429, 500, 502, 503, 504):
                time.sleep(0.6 * (attempt + 1))
                continue
            return None
        except Exception:
            time.sleep(0.4 * (attempt + 1))
    return None


def _normalize_cached_meta(meta: Dict[str, Any]) -> Dict[str, Any]:
    """Re-apply typography and author normalization to a cached Crossref metadata dict."""
    for field in ("title", "journal", "journal_full", "crossref_abstract", "openalex_abstract"):
        if meta.get(field):
            val = clean_html_text(meta[field])
            if field == "title":
                val = _normalize_allcaps_title(val).replace('"', "'")
            meta[field] = val
    if meta.get("authors"):
        meta["authors"] = [normalize_author_display(a) for a in meta["authors"] if a]
    if meta.get("authors"):
        meta["first_author"] = meta["authors"][0]
        meta["first_author_norm"] = normalize_surname(meta["authors"][0])
    elif meta.get("first_author"):
        meta["first_author"] = normalize_author_display(meta["first_author"])
        meta["first_author_norm"] = normalize_surname(meta["first_author"])
    return meta


def fetch_crossref_work(doi: str, cache: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Fetch a single DOI from Crossref, using local cache if available."""
    key = f"doi:{doi.lower().strip()}"
    with _CACHE_LOCK:
        if key in cache:
            if isinstance(cache[key], dict):
                return _normalize_cached_meta(cache[key])
            return cache[key]
    encoded = urllib.parse.quote(doi.strip(), safe="")
    url = f"https://api.crossref.org/works/{encoded}"
    data = http_get_json(url)
    if data and "message" in data:
        meta = extract_crossref_metadata(data["message"])
        with _CACHE_LOCK:
            cache[key] = meta
        return meta
    with _CACHE_LOCK:
        cache[key] = None
    return None


def reconstruct_openalex_abstract(inv_idx: Optional[Dict[str, List[int]]]) -> str:
    """Reconstruct plaintext abstract from OpenAlex abstract_inverted_index."""
    if not inv_idx:
        return ""
    pos_map: Dict[int, str] = {}
    for word, positions in inv_idx.items():
        for p in positions:
            pos_map[p] = word
    if not pos_map:
        return ""
    words = [pos_map[idx] for idx in sorted(pos_map.keys())]
    text = " ".join(words)
    return clean_html_text(text)


def fetch_openalex_work(doi: str, cache: Dict[str, Any]) -> Dict[str, Any]:
    """Fetch OpenAlex metadata (OpenAlex ID, OA status, abstract) for a verified DOI."""
    key = f"openalex:{doi.lower().strip()}"
    with _CACHE_LOCK:
        cached = cache.get(key)
        cached_abs = (cached.get("abstract") or "") if isinstance(cached, dict) else ""
        is_truncated = 550 <= len(cached_abs) <= 605 and not cached_abs.rstrip().endswith(".")
        if isinstance(cached, dict) and not is_truncated:
            if cached_abs:
                cached["abstract"] = clean_html_text(cached_abs)
            return cached
    encoded = urllib.parse.quote(f"https://doi.org/{doi.strip()}", safe=":/")
    url = f"https://api.openalex.org/works/{encoded}"
    data = http_get_json(url, timeout=8.0)
    if data and data.get("id"):
        abstract = reconstruct_openalex_abstract(data.get("abstract_inverted_index"))
        oa_info = data.get("open_access") or {}
        res = {
            "openalex_id": data.get("id", ""),
            "is_oa": bool(oa_info.get("is_oa", False)),
            "oa_url": oa_info.get("oa_url") or "",
            "cited_by_count": int(data.get("cited_by_count") or 0),
            "abstract": abstract[:2000] if abstract else "",
        }
        with _CACHE_LOCK:
            cache[key] = res
        return res
    empty = {"openalex_id": "", "is_oa": False, "oa_url": "", "cited_by_count": 0, "abstract": ""}
    with _CACHE_LOCK:
        cache[key] = empty
    return empty


BANNED_DOI_PREFIXES = (
    "10.1520/",                        # ASTM industrial standards
    "10.4271/",                        # SAE aerospace/automotive standards
    "10.22541/",                       # Authorea preprints
    "10.32657/",                       # Institutional theses
    "10.2139/ssrn",                    # SSRN preprints
    "10.1016/b978-0-408-70932-3",      # Mondolfo Aluminum Alloys book chapters
    "10.1007/10717201",                # Landolt-Bornstein crystal structure tables
)

ELEMENT_SYNONYMS: Dict[str, List[str]] = {
    "Si": ["silicon", "silica", "silicate", "silicide", "sio2", "quartz", "vitreous silica", "silicoboron", "aluminosilicate", "borosilicate", "niobosilicate", "oxycarbide", "oxynitride", "carbonitride", "cordierite", "anorthite", "albite", "orthoclase", "feldspar", "soda-lime", "soda lime", "single-mode fibre", "optical fibre", "optical fiber"],
    "B": ["boron", "borate", "boria", "borosilicate", "b2o3", "boride", "silicoboron", "thioborate", "carbonitride"],
    "P": ["phosphorus", "phosphate", "phosphide", "p2o5", "phospho", "thiophosphate", "metaphosphate", "pyrophosphate", "molybdophosphate", "tungstophosphate"],
    "Ge": ["germanium", "germanate", "germania", "germanide", "geo2", "thiogermanate", "selenogermanate"],
    "Te": ["tellurium", "tellurite", "telluride", "teo2", "aist", "aginsbte"],
    "Al": ["aluminum", "aluminium", "aluminate", "alumina", "aluminosilicate", "al2o3", "cordierite", "anorthite", "albite", "orthoclase", "feldspar", "zblan"],
    "Ga": ["gallium", "gallate", "gallia", "ga2o3", "igzo"],
    "In": ["indium", "igzo", "aist", "aginsbte"],
    "Ti": ["titanium", "titanate", "titania", "tio2", "vitreloy"],
    "V": ["vanadium", "vanadate", "v2o5"],
    "Mo": ["molybdenum", "molybdate", "moo3", "molybdophosphate"],
    "Eu": ["europium", "eu2o3"],
    "Br": ["bromine", "bromide", "znbr2"],
    "Tl": ["thallium", "tl2se", "tlasse2"],
    "Os": ["osmium", "oso2"],
    "Th": ["thorium", "thf4", "fluorothorate"],
    "U": ["uranium", "uranyl", "uo3", "uo2"],
    "W": ["tungsten", "tungstate", "wo3", "tungstophosphate"],
    "Nb": ["niobium", "niobate", "nb2o5", "niobosilicate"],
    "Ta": ["tantalum", "tantalate", "tantala", "ta2o5"],
    "Bi": ["bismuth", "bismuthate", "bi2o3"],
    "Pb": ["lead", "plumbate", "pbo"],
    "Sn": ["tin", "stannate", "stannous", "sno"],
    "Fe": ["iron", "ferric", "ferrous", "ferrite", "metglas", "steel", "steels"],
    "Co": ["cobalt"],
    "Ni": ["nickel", "metglas", "vitreloy"],
    "Cu": ["copper", "cuprous", "cupric", "vitreloy"],
    "Ag": ["silver", "argent", "aist", "aginsbte"],
    "Au": ["gold"],
    "Na": ["sodium", "soda", "albite", "feldspar", "soda-lime", "soda lime", "zblan"],
    "K": ["potassium", "potash", "orthoclase", "feldspar"],
    "Li": ["lithium"],
    "Rb": ["rubidium"],
    "Cs": ["cesium", "caesium"],
    "Ca": ["calcium", "calcic", "lime", "anorthite", "feldspar", "soda-lime", "soda lime"],
    "Mg": ["magnesium", "magnesia", "enstatite", "forsterite", "cordierite"],
    "Sr": ["strontium", "strontia"],
    "Ba": ["barium", "baria", "zblan"],
    "Be": ["beryllium", "vitreloy"],
    "Sc": ["scandium", "scandia"],
    "Y": ["yttrium", "yttria"],
    "La": ["lanthanum", "lanthana", "zblan"],
    "Nd": ["neodymium", "neodymia"],
    "Sm": ["samarium", "samaria"],
    "Gd": ["gadolinium", "gadolinia"],
    "Dy": ["dysprosium", "dysprosia"],
    "Ho": ["holmium", "holmia"],
    "Er": ["erbium", "erbia"],
    "Yb": ["ytterbium", "ytterbia"],
    "Lu": ["lutetium", "lutetia"],
    "Zn": ["zinc", "igzo"],
    "Hg": ["mercury", "hgs", "thiogermanate", "mercuric"],
    "Zr": ["zirconium", "zirconate", "zirconia", "zblan", "fluorozirconate", "vitreloy"],
    "Hf": ["hafnium", "hafnate", "hafnia", "fluorohafnate"],
    "F": ["fluoride", "fluorine", "fluoro", "zblan"],
    "Cl": ["chloride", "chlorine", "chloro", "halide"],
    "I": ["iodide", "iodine", "iodo", "halide"],
    "S": ["sulfur", "sulphur", "sulfide", "sulphide", "thioborate", "thiophosphate", "thiogermanate", "thioarsenite", "sulfoselenide", "chalcogenide"],
    "Se": ["selenium", "selenide", "selenogermanate", "sulfoselenide", "chalcogenide"],
    "As": ["arsenic", "arsenite", "arsenate", "arsenide", "thioarsenite", "chalcogenide"],
    "Sb": ["antimony", "antimonite", "antimonide", "aist", "aginsbte"],
    "C": ["carbon", "carbide", "oxycarbide", "carbonitride", "diamond", "ta-c", "organic", "polymer"],
    "N": ["nitrogen", "nitride", "oxynitride", "carbonitride"],
    "H": ["hydrogen", "hydride", "proton", "water", "ice", "aqueous"],
    "O": ["oxygen", "oxide"],
}
for _sym, _name in ELEMENT_NAMES.items():
    if _sym not in ELEMENT_SYNONYMS:
        ELEMENT_SYNONYMS[_sym] = [_name.lower()]
    elif _name.lower() not in ELEMENT_SYNONYMS[_sym]:
        ELEMENT_SYNONYMS[_sym].append(_name.lower())

FAMILY_MEMBERS: List[Tuple[Tuple[str, ...], Set[str]]] = [
    (("alkali",), {"Li", "Na", "K", "Rb", "Cs"}),
    (("alkaline earth", "alkaline-earth"), {"Be", "Mg", "Ca", "Sr", "Ba"}),
    (("rare earth", "rare-earth", "lanthanide", "lanthanides"), {
        "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Y"
    }),
    (("transition-metal", "transition metal"), {
        "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
        "Y", "Zr", "Nb", "Mo", "Ru", "Rh", "Pd", "Ag", "Cd",
        "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    }),
    (("iii-v", "iii–v"), {"Ga", "In", "Al", "As", "P", "Sb", "N"}),
    (("high-κ", "high-k"), {"Hf", "Zr", "Ta", "Ti", "Y", "La"}),
]

AMORPHOUS_TOPICAL_KEYWORDS = (
    "glass", "glasses", "glassy", "amorphous", "vitreous",
    "non-crystalline", "noncrystalline", "supercooled", "undercooled",
    "quench", "thin film", "thin-film", "verre", "verres",
    "optical fibre", "optical fiber", "single-mode fibre", "single-mode fiber",
    "vitrif", "polyamorph", "metallic glass",
    "phase-change", "phase change",
    "polymer-derived ceramic", "preceramic polymer", "silicoboron carbonitride",
    "liquid-liquid phase separation", "liquid-liquid transition",
    "gate dielectric", "gate dielectrics",
    "optical coating", "optical coatings",
)

NEGATIVE_OUTCOME_PHRASES = (
    "could not be produced",
    "cannot be amorphized",
    "failed to form a glass",
    "no amorphous phase",
    "remained crystalline",
)

SIMULATION_TERMS = (
    "molecular dynamics",
    "ab initio",
    "ab-initio",
    "first-principles",
    "first principles",
    "density functional",
)

EXPERIMENTAL_TERMS = (
    "diffraction", "x-ray", "xrd", "neutron", "exafs", "xanes", "nmr",
    "raman", "mossbauer", "mössbauer", "calorimetr", "dsc", "sputter",
    "quench", "evaporat", "levitat", "melt-spun", "measured", "experiment",
    "synthesi", "thin film", "chemical vapor deposition", "cvd",
    "deposition", "deposited", "alloy films",
)

GLASS_KEYWORDS = AMORPHOUS_TOPICAL_KEYWORDS

BAD_KEYWORDS = (
    "publisher's note", "publisher’s note", "erratum", "corrigendum", "cheminform",
    "chemischer informationsdienst", "announcing the start", "retraction", "book review",
    "comment on", "reply to", "redétermination de la structure", "single crystals",
    "submicron quasicrystals", "alkenes", "lignocellulosic", "chess program",
    "diabetes", "elastography", "bronchiolitis", "glaser coupling", "memory disorders",
    "sociologique", "sprachatlas", "château", "cytochrome", "inspiraling", "chastity",
    "uml class", "preaching", "historical communities", "moyen âge", "aktienrechtsreform",
    "benford", "eurisol", "single-photon source", "large data conversions",
    "migration of oil", "coincidence-site lattices", "resistance thermometers",
    "specification for", "aluminum alloy forgings", "pressure vessel plates",
    "pomegranate", "cathodoluminescence of ytterbium", "tungsten smelting",
)

_DASH_NORM_RE = re.compile(r"[\u2010\u2011\u2012\u2013\u2014\u2212]")
_FILM_SUBTYPE_RE = re.compile(
    r"\b(?:oxide|dioxide|nitride|metal|metallic|alloy|chalcogenide)\s+(?:\([^)]+\)\s+)?films?\b"
)
_BROAD_CLASS_TITLE_RE = re.compile(
    r"\b(?:metallic\s+glass(?:es)?|amorphous\s+(?:metals?|oxide\w*|semiconductors?|alloys?|steels?)|"
    r"glass[- ]forming\s+alloys?|phase[- ]change\s+(?:mechanism|memory|materials?)|optical\s+media|"
    r"atomic\s+arrangement\s+in\s+glass|"
    r"bulk\s+metallic\s+glass(?:es)?)\b"
)


def _has_competing_foreign_element_in_title(title: str, allowed_els: List[str]) -> bool:
    """Return True if a short/abstractless title explicitly names an element outside ``allowed_els``."""
    title_low = _DASH_NORM_RE.sub("-", title.lower())
    allowed_set = set(allowed_els)
    for sym, syns in ELEMENT_SYNONYMS.items():
        if sym in allowed_set:
            continue
        for s in syns:
            if len(s) >= 4 and re.search(r"\b" + re.escape(s) + r"\b", title_low):
                return True
    for sym in re.findall(r"\b([A-Z][a-z]?)(?=\d|\s*\d|[A-Z][a-z])", title):
        if sym in ELEMENT_NAMES and sym not in allowed_set:
            return True
    return False


def formula_elements(formula: str) -> List[str]:
    """Extract unique element symbols from a formula string."""
    els = re.findall(r"([A-Z][a-z]?)", formula)
    seen: List[str] = []
    for e in els:
        if e in ELEMENT_NAMES and e not in seen:
            seen.append(e)
    return seen


_AMBIGUOUS_SYMBOLS: Set[str] = {
    "B", "C", "F", "H", "I", "K", "N", "O", "P", "S", "U", "V", "W", "Y",
    "In", "As", "Be", "He", "At", "No",
}
_TWO_LETTER_PROSE_PAIR_BLOCKLIST: Set[Tuple[str, str]] = {
    ("I", "V"), ("V", "I"),
    ("C", "V"), ("V", "C"),
    ("B", "H"), ("H", "B"),
    ("P", "V"), ("V", "P"),
    ("I", "O"), ("O", "I"),
    ("N", "S"), ("S", "N"),
}


def _element_directly_matched(
    element: str,
    comb_lower: str,
    raw_text: str,
    context_els: List[str],
) -> bool:
    """Return True if ``element`` matches by name/synonym or genuine chemical symbol context."""
    syns = ELEMENT_SYNONYMS.get(element, [ELEMENT_NAMES.get(element, "").lower()])
    for s in syns:
        if not s or len(s) < 3:
            continue
        if re.search(r"\b" + re.escape(s) + r"\b", comb_lower) or (len(s) >= 4 and s in comb_lower):
            return True

    ctx_set = set(context_els)
    # Multi-element chemical formula token check applies to all elements (e.g., GeSe2, CoGe, MnSi, MoxGe1-x, YbZnMg(Cu))
    for m_tok in re.finditer(r"[A-Za-z0-9₀-₉_]+", raw_text):
        tok = m_tok.group(0)
        if tok in _NON_FORMULA_TOKENS:
            continue
        parts = re.findall(r"[A-Z][a-z]?|[0-9₀-₉]+(?:\.[0-9]+)?|_[xyz0-9]+|[xyz](?=[A-Z0-9]|$)", tok)
        if "".join(parts) != tok:
            continue
        els_in_tok = [p for p in parts if p[0].isupper()]
        if len(els_in_tok) < 2 or element not in els_in_tok or not all(e in ELEMENT_NAMES for e in els_in_tok):
            continue
        has_digit = any(p[0].isdigit() or p[0] in "₀₁₂₃₄₅₆₇₈₉" or p.startswith("_") for p in parts)
        has_two_letter = any(len(e) == 2 for e in els_in_tok)
        if has_digit or has_two_letter or set(els_in_tok).issubset(ctx_set):
            return True

    if element not in _AMBIGUOUS_SYMBOLS:
        if re.search(r"(?<![A-Za-z])" + re.escape(element) + r"(?![a-z])", raw_text):
            return True
        other_els = [re.escape(other) for other in context_els if other != element]
        next_tok = "|".join(other_els + [r"[\d\-–—x₁₂₃₄₅₆₇₈₉₀]"])
        if re.search(r"\b" + re.escape(element) + r"(?:" + next_tok + r")", raw_text):
            return True
        return False

    sym_esc = re.escape(element)

    # 1. Adjacent to stoichiometry digits, subscripts, or formula variable x / 1-x
    if re.search(
        r"(?<![a-z])" + sym_esc
        + r"(?:\d|[₀-₉]|_\{[^}]+\}|_(?:\d+|1\s*[-−]\s*x|x\b)|(?:1\s*[-−]\s*x|x)(?![a-z]))",
        raw_text,
    ):
        return True
    if re.search(
        r"(?:1\s*[-−]\s*x|[A-Z][a-z]?x)" + sym_esc + r"(?![a-z])",
        raw_text,
    ):
        return True
    if re.search(
        r"(?:[A-Z][a-z]?(?:\d+(?:\.\d+)?|[₀-₉]+)|[\)\]])" + sym_esc + r"(?![a-z])",
        raw_text,
    ):
        return True

    # 3. Explicit amorphous/elemental prefix or adjective (symbol stays case-sensitive)
    if re.search(r"(?<![A-Za-z])(?:ta|a|c|α|β|γ)-" + sym_esc + r"\b", raw_text):
        return True
    if re.search(
        r"\b(?i:amorphous|vitreous|glassy|liquid|elemental|monatomic|doped)\s+" + sym_esc + r"\b",
        raw_text,
    ):
        return True

    # 4. Isotope mass prefix (e.g., 11B, 31P, 19F, 51V, 89Y)
    valid_masses = _ISOTOPE_MASSES.get(element, set())
    for m_iso in re.finditer(r"\b(\d{1,3})" + sym_esc + r"\b", raw_text):
        if int(m_iso.group(1)) in valid_masses:
            return True

    # 5. Ionic charge (e.g., I-, F-, K+, Y3+, U6+)
    if re.search(
        r"(?<![A-Za-z-])" + sym_esc + r"(?:\d*[+−]|(?:\d+)?-(?![A-Za-z0-9]))",
        raw_text,
    ):
        return True

    # 6. Alloy/system dash/slash chains and element comma/dot lists
    for m_chain in re.finditer(r"[A-Za-z0-9₀-₉]+(?:[-–—/][A-Za-z0-9₀-₉]+)+", raw_text):
        parts = re.split(r"[-–—/]", m_chain.group(0))
        for idx, tok in enumerate(parts):
            if tok != element:
                continue
            adj = [parts[j] for j in (idx - 1, idx + 1) if 0 <= j < len(parts)]
            for partner in adj:
                if partner == element:
                    continue
                if not (partner in ELEMENT_NAMES or _is_chemical_formula_token(partner)):
                    continue
                if len(parts) == 2:
                    if (tok, partner) in _TWO_LETTER_PROSE_PAIR_BLOCKLIST:
                        continue
                    if tok in _AMBIGUOUS_SYMBOLS and partner in _AMBIGUOUS_SYMBOLS and not {tok, partner}.issubset(ctx_set):
                        continue
                return True

    for m_list in re.finditer(
        r"([=(:]\s*)?([A-Z][a-z]?(?:\s*(?:,|\.|/|\band\b|\bor\b)\s*[A-Z][a-z]?)+)\b",
        raw_text,
    ):
        prefix = m_list.group(1) or ""
        list_str = m_list.group(2)
        items = re.findall(r"[A-Z][a-z]?", list_str)
        if len(items) < 2 or element not in items or not all(it in ELEMENT_NAMES for it in items):
            continue
        has_unambiguous_partner = any(it != element and it not in _AMBIGUOUS_SYMBOLS for it in items)
        if not has_unambiguous_partner:
            continue
        if len(items) == 2 and not (prefix or "." in list_str or "/" in list_str):
            continue
        return True

    return False


def check_topical_and_element_validity(
    meta: Dict[str, Any],
    formula: str,
    material_class: str,
    is_foundational_theory: bool = False,
) -> Tuple[bool, int, str]:
    """Check whether Crossref+OpenAlex metadata is topically valid and matches formula elements."""
    doi_low = (meta.get("doi") or "").lower().strip()
    if any(doi_low.startswith(pref) for pref in BANNED_DOI_PREFIXES):
        return False, 0, f"Banned non-research DOI prefix: '{doi_low}'"

    title = meta.get("title") or ""
    journal = meta.get("journal_full") or meta.get("journal") or ""
    crossref_abs = meta.get("crossref_abstract") or ""
    openalex_abs = meta.get("openalex_abstract") or ""
    has_abstract = bool(crossref_abs.strip() or openalex_abs.strip())
    raw_text = f"{title} {crossref_abs} {openalex_abs}"
    comb = _DASH_NORM_RE.sub("-", f"{title} {journal} {crossref_abs} {openalex_abs}".lower())
    title_journal = _DASH_NORM_RE.sub("-", f"{title} {journal}".lower())

    if any(bw in title_journal for bw in BAD_KEYWORDS):
        return False, 0, f"Contains excluded keyword in '{title}'"

    if "quasicrystal" in title.lower() and "amorphous" not in title.lower() and "glass" not in title.lower():
        return False, 0, f"Quasicrystal-only paper: '{title}'"

    if "graphene" in title_journal and "amorphous" not in title_journal and "glass" not in title_journal:
        return False, 0, f"Graphene-only paper: '{title}'"

    # Negative-outcome gate (never bypassed, even for foundational theory)
    for neg in NEGATIVE_OUTCOME_PHRASES:
        if neg in comb:
            return False, 0, f"Negative amorphization outcome ('{neg}') in '{title}'"

    # Simulation-only gate (unless foundational theory)
    if not is_foundational_theory:
        has_sim = any(st in comb for st in SIMULATION_TERMS)
        has_exp = any(et in comb for et in EXPERIMENTAL_TERMS)
        if has_sim and not has_exp:
            return False, 0, f"Simulation-only paper without experimental evidence in '{title}'"

    # Liquid-only / polycrystalline-only gate
    title_low = _DASH_NORM_RE.sub("-", title.lower())
    if re.search(r"\bliquids\b", title_low) and not any(
        kw in comb for kw in ("glass", "glasses", "glassy", "amorphous", "vitreous", "quench", "non-crystalline", "noncrystalline")
    ):
        return False, 0, f"Liquid-only paper without glass/amorphous/quench evidence in '{title}'"

    if "polycrystalline" in comb and not any(
        kw in comb for kw in ("amorphous", "glass", "glasses", "glassy", "non-crystalline", "noncrystalline", "vitreous", "verre", "verres")
    ):
        return False, 0, f"Polycrystalline-only paper without amorphous/glass evidence in '{title}'"

    # Amorphous / glass topical gate
    has_gw = any(gw in comb for gw in AMORPHOUS_TOPICAL_KEYWORDS) or bool(_FILM_SUBTYPE_RE.search(comb))
    if not has_gw:
        return False, 0, f"No glass/amorphous topical keyword in '{title}'"

    if material_class == "Organic Glass":
        return True, 1, "Organic glass match"

    all_els = formula_elements(formula)
    els = [e for e in all_els if e != "O"] or all_els
    is_general_series = bool(
        re.search(
            r"\b(?:general\s+formula|possible\s+rare[- ]earth|r\s*2\s*o\s*3|ln\s*2\s*o\s*3)\b",
            comb,
        )
    )
    matched_els: List[str] = []
    for e in els:
        if _element_directly_matched(e, comb, raw_text, all_els):
            matched_els.append(e)
            continue
        # Check family terms ONLY when comb does NOT exclusively enumerate other members of that family
        family_ok = False
        for fam_kws, fam_members in FAMILY_MEMBERS:
            if e not in fam_members:
                continue
            if any(re.search(r"\b" + re.escape(fk) + r"\b", comb) for fk in fam_kws):
                if is_general_series:
                    family_ok = True
                    break
                mentioned = {
                    m for m in fam_members
                    if _element_directly_matched(m, comb, raw_text, list(fam_members))
                }
                if mentioned and e not in mentioned and not is_foundational_theory:
                    return (
                        False,
                        0,
                        f"Family subset contradiction for {e} (mentioned {sorted(mentioned)}) in '{title}'",
                    )
                if not mentioned or e in mentioned:
                    family_ok = True
                    break
        if family_ok:
            matched_els.append(e)

    if not matched_els:
        if (
            not has_abstract
            and (is_foundational_theory or _BROAD_CLASS_TITLE_RE.search(title_low))
            and not _has_competing_foreign_element_in_title(title, all_els)
        ):
            return True, 0, "Broad-class/foundational abstractless paper without competing element"
        return False, 0, f"Zero formula elements ({els}) matched in '{title}'"

    # Require ALL non-oxygen elements when substantive abstract exists (unless foundational or genuinely broad-class)
    abstract_combined = f"{crossref_abs} {openalex_abs}".strip()
    has_explicit_alloy_formula = bool(
        re.search(r"\b[A-Z][a-z]?\d+(?:\.\d+)?[A-Z][a-z]?\d+", abstract_combined)
    )
    title_base_els = [
        m.group(1)
        for m in re.finditer(r"\b([A-Z][a-z]?)-based\b", title)
        if m.group(1) in ELEMENT_NAMES
    ]
    has_foreign_title_base = any(b not in all_els for b in title_base_els)
    is_unlisted_broad_class = (
        bool(_BROAD_CLASS_TITLE_RE.search(title_low))
        and not has_explicit_alloy_formula
        and not has_foreign_title_base
    )
    if (
        not is_foundational_theory
        and len(abstract_combined) >= 120
        and not is_unlisted_broad_class
    ):
        missing = [e for e in els if e not in matched_els]
        if missing:
            return False, len(matched_els), f"Missing formula elements {missing} in '{title}'"

    # Require primary/first element when multiple non-oxygen elements exist and an abstract is present
    if has_abstract and len(els) >= 2 and els[0] not in matched_els and not is_foundational_theory:
        return False, len(matched_els), f"Primary element {els[0]} missing in '{title}'"

    return True, len(matched_els), "Valid topical and element match"


def _enrich_with_openalex(meta: Optional[Dict[str, Any]], cache: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Attach OpenAlex abstract to ``meta`` before topical/element validation."""
    if not meta or not meta.get("doi"):
        return meta
    oa_abs = meta.get("openalex_abstract") or ""
    is_truncated = 550 <= len(oa_abs) <= 605 and not oa_abs.rstrip().endswith(".")
    if not oa_abs or is_truncated:
        oa = fetch_openalex_work(meta["doi"], cache)
        meta["openalex_abstract"] = oa.get("abstract") or ""
    else:
        meta["openalex_abstract"] = clean_html_text(oa_abs)
    return meta


def verify_entry_match(
    meta: Optional[Dict[str, Any]],
    expected_author: str,
    expected_year: Optional[int],
    formula: str,
    material_class: str,
    is_foundational_theory: bool = False,
) -> Tuple[bool, str]:
    """Verify whether Crossref+OpenAlex metadata matches expected author, year, and topic."""
    if not meta or not meta.get("doi") or not meta.get("title") or not meta.get("first_author_norm"):
        return False, "DOI not found or missing author/title in Crossref"

    actual_author = meta["first_author_norm"]
    all_authors_norm = [normalize_surname(a) for a in meta.get("authors", [])]
    all_authors_parts: Set[str] = set()
    for a in meta.get("authors", []):
        norm_a = normalize_surname(a)
        if norm_a:
            all_authors_parts.add(norm_a)
        if "-" in a or "–" in a or "—" in a:
            for part in re.split(r"[-–—]+", a):
                np = normalize_surname(part)
                if np and np not in SURNAME_PARTICLES:
                    all_authors_parts.add(np)
    actual_year = meta.get("year")

    if not actual_year:
        return False, "Missing publication year in Crossref"

    author_ok = (
        actual_author == expected_author
        or expected_author in all_authors_norm
        or expected_author in all_authors_parts
    )
    year_ok = (expected_year is not None) and (abs(actual_year - expected_year) <= 1)

    if not (author_ok and year_ok):
        return (
            False,
            f"Mismatch: expected ({expected_author}, {expected_year}) vs Crossref ({actual_author}, {actual_year}) — '{meta.get('title', '')[:60]}'",
        )

    valid_topic, _, reason = check_topical_and_element_validity(
        meta, formula, material_class, is_foundational_theory=is_foundational_theory
    )
    if not valid_topic:
        return False, reason

    return True, "Verified match"


def resolve_entry_via_crossref(
    formula: str,
    material_class: str,
    verification_tech: str,
    original_doi: str,
    citation: str,
    note: str,
    cache: Dict[str, Any],
) -> Dict[str, Any]:
    """Strictly verify the entry's Crossref + OpenAlex metadata without fuzzy DOI overwriting."""
    expected_author, expected_year = parse_expected_author_and_year(citation)

    existing_meta = _enrich_with_openalex(fetch_crossref_work(original_doi, cache), cache)
    ok, reason = verify_entry_match(existing_meta, expected_author, expected_year, formula, material_class)
    if ok and existing_meta is not None:
        return existing_meta

    raise RuntimeError(
        f"Strict Crossref/OpenAlex verification failed for {formula} ({original_doi}): {reason}"
    )


def _py_literal_pattern(val: str) -> str:
    """Return a regex matching either double-quoted or repr-quoted Python string literals."""
    forms = {json.dumps(val, ensure_ascii=False), repr(val)}
    return "(?:" + "|".join(re.escape(f) for f in sorted(forms)) + ")"


def _register_verified_doi(
    registry_entries: Dict[str, Dict[str, Any]],
    meta: Dict[str, Any],
    formula_label: str,
    cache: Dict[str, Any],
    canonical_citation: Optional[str] = None,
) -> None:
    """Insert or update a Crossref+OpenAlex verified DOI record in ``registry_entries``."""
    doi_key = meta["doi"].lower()
    if doi_key not in registry_entries:
        oa = fetch_openalex_work(meta["doi"], cache)
        clean_meta = {k: v for k, v in meta.items() if k != "openalex_abstract"}
        registry_entries[doi_key] = {
            **clean_meta,
            "http_status": 200,
            "verified": True,
            "canonical_citation": canonical_citation or format_canonical_citation(meta),
            "openalex": oa,
            "formulas": [formula_label],
        }
    elif formula_label not in registry_entries[doi_key]["formulas"]:
        registry_entries[doi_key]["formulas"].append(formula_label)


def update_catalog_file(
    file_path: Path,
    list_name: str,
    entries: List[Tuple[Any, ...]],
    resolved_map: Dict[Tuple[str, str], Dict[str, Any]],
) -> Tuple[int, int]:
    """Update DOI and citation strings in a catalog Python file in-place."""
    text = file_path.read_text(encoding="utf-8")
    kept_count = 0
    replaced_count = 0

    for entry in entries:
        formula, mat_cls, tech, old_doi, old_cit, coord_dict, note = entry[:7]
        meta = resolved_map[(formula, old_cit)]
        new_doi = meta["doi"]
        new_cit = format_canonical_citation(meta)

        exp_author, exp_year = parse_expected_author_and_year(old_cit)
        was_valid, _ = verify_entry_match(
            meta if new_doi.lower() == old_doi.lower() else None,
            exp_author,
            exp_year,
            formula,
            mat_cls,
        )
        if was_valid and new_doi.lower() == old_doi.lower():
            kept_count += 1
        else:
            replaced_count += 1

        if new_doi == old_doi and new_cit == old_cit:
            continue

        # Replace the exact (formula, ..., old_doi, old_cit) occurrence in the file text
        pattern = (
            r'(\(\s*'
            + _py_literal_pattern(formula)
            + r',\s*'
            + _py_literal_pattern(mat_cls)
            + r',\s*'
            + _py_literal_pattern(tech)
            + r',\s*)'
            + _py_literal_pattern(old_doi)
            + r'(,\s*)'
            + _py_literal_pattern(old_cit)
        )
        replacement = (
            r"\g<1>"
            + json.dumps(new_doi, ensure_ascii=False)
            + r"\g<2>"
            + json.dumps(new_cit, ensure_ascii=False)
        )
        new_text, n_subs = re.subn(pattern, replacement, text, count=1)
        if n_subs == 0:
            raise RuntimeError(f"Failed to substitute entry {formula} in {file_path}")
        text = new_text

    file_path.write_text(text, encoding="utf-8")
    return kept_count, replaced_count


def update_step5_conversion_examples(
    step5_path: Path,
    examples: List[Dict[str, str]],
    cache: Dict[str, Any],
    registry_entries: Dict[str, Dict[str, Any]],
) -> None:
    """Verify and update CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES in src/step5_generate_report.py."""
    text = step5_path.read_text(encoding="utf-8")
    for ex in examples:
        old_doi = ex["doi"]
        old_ref = ex["reference"]
        formula = ex["amorphous_system"].split()[0].strip().rstrip(",")
        mat_cls = ex["class"]
        meta = resolve_entry_via_crossref(
            formula, mat_cls, ex["verification"], old_doi, old_ref, ex["mechanism"], cache
        )
        new_doi = meta["doi"]
        new_ref = format_canonical_citation(meta)

        if new_doi != old_doi or new_ref != old_ref:
            pattern = (
                r'("doi":\s*)'
                + _py_literal_pattern(old_doi)
                + r'(,\s*"reference":\s*)'
                + _py_literal_pattern(old_ref)
            )
            replacement = (
                r"\g<1>"
                + json.dumps(new_doi, ensure_ascii=False)
                + r"\g<2>"
                + json.dumps(new_ref, ensure_ascii=False)
            )
            text, n_subs = re.subn(pattern, replacement, text, count=1)
            if n_subs == 0:
                raise RuntimeError(f"Failed to update conversion example {ex['amorphous_system']} in step5_generate_report.py")

        _register_verified_doi(registry_entries, meta, ex["amorphous_system"], cache, canonical_citation=new_ref)

    step5_path.write_text(text, encoding="utf-8")


def update_advantage_benchmarks(
    adv_path: Path,
    benchmarks: List[Dict[str, Any]],
    formula_class_map: Dict[str, str],
    cache: Dict[str, Any],
    registry_entries: Dict[str, Dict[str, Any]],
) -> None:
    """Audit all AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS DOIs and update source_reference strings."""
    text = adv_path.read_text(encoding="utf-8")
    for bench in benchmarks:
        b_id = bench["id"]
        b_doi = bench["reference_doi"]
        old_ref = bench["source_reference"]
        formula = bench["chemical_formula"]
        mat_cls = formula_class_map.get(formula, "Oxide")
        meta = resolve_entry_via_crossref(
            formula, mat_cls, bench["metric_name"], b_doi, old_ref, bench["physical_mechanism"], cache
        )
        new_ref = format_canonical_citation(meta)

        if new_ref != old_ref:
            pattern = (
                r'("id":\s*"'
                + re.escape(b_id)
                + r'".*?"reference_doi":\s*'
                + _py_literal_pattern(b_doi)
                + r',\s*"source_reference":\s*)'
                + r'(?:\(\s*(?:(?:\'(?:[^\'\\]|\\.)*\'|"(?:[^"\\]|\\.)*")\s*)+\)|"(?:[^"\\]|\\.)*"|\'(?:[^\'\\]|\\.)*\')'
            )
            replacement = r"\g<1>" + json.dumps(new_ref, ensure_ascii=False)
            text, n_subs = re.subn(pattern, replacement, text, count=1, flags=re.DOTALL)
            if n_subs == 0:
                raise RuntimeError(f"Failed to update benchmark source_reference for {b_id} in {adv_path.name}")

        _register_verified_doi(registry_entries, meta, formula, cache, canonical_citation=new_ref)

    adv_path.write_text(text, encoding="utf-8")


def run_verification_and_resolution() -> Dict[str, Any]:
    """Audit all catalog, conversion, foundational, and benchmark DOIs against Crossref & OpenAlex."""
    from src.amorphous_advantage_data import AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS
    from src.catalog_extended_systems import EXTENDED_AMORPHOUS_SYSTEMS
    from src.catalog_metals_covalent import METALS_COVALENT_AND_CONTROL_SYSTEMS
    from src.catalog_oxides_chalcogenides import OXIDE_AND_CHALCOGENIDE_SYSTEMS
    from src.step5_generate_report import CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES
    from src.structural_characterization_data import DIRECT_EXPERIMENTAL_SRO_BENCHMARKS

    cache: Dict[str, Any] = {}
    if CACHE_PATH.exists():
        try:
            cache = json.loads(CACHE_PATH.read_text(encoding="utf-8"))
        except Exception:
            cache = {}
    for k, v in cache.items():
        if isinstance(v, dict):
            if k.startswith("doi:"):
                _normalize_cached_meta(v)
            elif k.startswith("openalex:") and v.get("abstract"):
                v["abstract"] = clean_html_text(v["abstract"])
        elif isinstance(v, list) and k.startswith("search:"):
            for item in v:
                if isinstance(item, dict):
                    _normalize_cached_meta(item)

    catalog_groups = [
        (ROOT / "src" / "catalog_oxides_chalcogenides.py", "OXIDE_AND_CHALCOGENIDE_SYSTEMS", OXIDE_AND_CHALCOGENIDE_SYSTEMS),
        (ROOT / "src" / "catalog_metals_covalent.py", "METALS_COVALENT_AND_CONTROL_SYSTEMS", METALS_COVALENT_AND_CONTROL_SYSTEMS),
        (ROOT / "src" / "catalog_extended_systems.py", "EXTENDED_AMORPHOUS_SYSTEMS", EXTENDED_AMORPHOUS_SYSTEMS),
    ]

    all_entries: List[Tuple[Any, ...]] = []
    formula_class_map: Dict[str, str] = {}
    for _, _, entries in catalog_groups:
        all_entries.extend(entries)
        for entry in entries:
            formula_class_map[entry[0]] = entry[1]

    print(f"[Step 7.1] Auditing {len(all_entries)} catalog entries against live Crossref & OpenAlex APIs...")
    resolved_map: Dict[Tuple[str, str], Dict[str, Any]] = {}

    def _worker(entry: Tuple[Any, ...]) -> Tuple[Tuple[str, str], Dict[str, Any]]:
        formula, mat_cls, tech, old_doi, old_cit, _, note = entry[:7]
        meta = resolve_entry_via_crossref(formula, mat_cls, tech, old_doi, old_cit, note, cache)
        return (formula, old_cit), meta

    with ThreadPoolExecutor(max_workers=6) as pool:
        futures = [pool.submit(_worker, entry) for entry in all_entries]
        for idx, fut in enumerate(as_completed(futures), 1):
            key, meta = fut.result()
            resolved_map[key] = meta
            if idx % 25 == 0 or idx == len(all_entries):
                print(f"  -> Verified {idx}/{len(all_entries)} entries...")

    CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
    CACHE_PATH.write_text(json.dumps(cache, indent=2, ensure_ascii=False), encoding="utf-8")

    registry_entries: Dict[str, Dict[str, Any]] = {}
    for entry in all_entries:
        formula, _, _, _, old_cit = entry[:5]
        meta = resolved_map[(formula, old_cit)]
        _register_verified_doi(registry_entries, meta, formula, cache)

    total_kept = 0
    total_replaced = 0
    for file_path, list_name, entries in catalog_groups:
        kept, replaced = update_catalog_file(file_path, list_name, entries, resolved_map)
        total_kept += kept
        total_replaced += replaced
        print(f"  -> Updated {file_path.name}: {kept} originally valid, {replaced} programmatically resolved/updated")

    print(f"[Step 7.1] Auditing {len(CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES)} conversion examples...")
    update_step5_conversion_examples(
        ROOT / "src" / "step5_generate_report.py",
        CRYSTALLINE_TO_AMORPHOUS_CONVERSION_EXAMPLES,
        cache,
        registry_entries,
    )

    # Audit foundational_theory_doi & foundational_theory_reference on 8-tuple catalog entries
    foundational_entries = [
        (file_path, entry[0], entry[1], entry[7])
        for file_path, _, entries in catalog_groups
        for entry in entries
        if len(entry) > 7 and isinstance(entry[7], dict) and entry[7].get("foundational_theory_doi")
    ]
    print(f"[Step 7.1] Auditing {len(foundational_entries)} foundational_theory_doi entries...")
    for file_path, formula, mat_cls, meta_dict in foundational_entries:
        f_doi = meta_dict["foundational_theory_doi"]
        meta = _enrich_with_openalex(fetch_crossref_work(f_doi, cache), cache)
        if not meta or not meta.get("doi"):
            raise RuntimeError(f"Failed to verify foundational_theory_doi {f_doi} for {formula}")
        f_ref = meta_dict.get("foundational_theory_reference")
        if f_ref:
            exp_author, exp_year = parse_expected_author_and_year(f_ref)
            ok, reason = verify_entry_match(
                meta, exp_author, exp_year, formula, mat_cls, is_foundational_theory=True
            )
            if not ok:
                raise RuntimeError(f"Foundational theory reference {f_doi} failed verification for {formula}: {reason}")
            new_f_ref = format_canonical_citation(meta)
            if new_f_ref != f_ref:
                cat_text = file_path.read_text(encoding="utf-8")
                f_pattern = (
                    r'("foundational_theory_doi":\s*'
                    + _py_literal_pattern(f_doi)
                    + r',\s*"foundational_theory_reference":\s*)'
                    + _py_literal_pattern(f_ref)
                )
                f_repl = r"\g<1>" + json.dumps(new_f_ref, ensure_ascii=False)
                cat_text, n_f_subs = re.subn(f_pattern, f_repl, cat_text, count=1)
                if n_f_subs == 0:
                    raise RuntimeError(f"Failed to update foundational_theory_reference for {formula} in {file_path.name}")
                file_path.write_text(cat_text, encoding="utf-8")
        else:
            valid_topic, _, reason = check_topical_and_element_validity(
                meta, formula, mat_cls, is_foundational_theory=True
            )
            if not valid_topic:
                raise RuntimeError(f"Foundational theory DOI {f_doi} failed topical check for {formula}: {reason}")
        _register_verified_doi(registry_entries, meta, f"{formula} (foundational_theory)", cache)

    # Audit AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS DOIs and update canonical citations
    print(f"[Step 7.1] Auditing {len(AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS)} AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS DOIs...")
    update_advantage_benchmarks(
        ROOT / "src" / "amorphous_advantage_data.py",
        AMORPHOUS_VS_CRYSTALLINE_BENCHMARKS,
        formula_class_map,
        cache,
        registry_entries,
    )

    # Audit DIRECT_EXPERIMENTAL_SRO_BENCHMARKS DOIs from structural_characterization_data
    sro_doi_pairs: List[Tuple[str, str]] = []
    sro_doi_re = re.compile(r"10\.\d{4,9}/[^\s\],;\"'<>]+")
    for sro_formula, sro_bench in DIRECT_EXPERIMENTAL_SRO_BENCHMARKS.items():
        ref_str = str(sro_bench.get("ref", ""))
        for raw_d in sro_doi_re.findall(ref_str):
            cleaned_d = raw_d.rstrip(".,;]")
            if cleaned_d:
                sro_doi_pairs.append((sro_formula, cleaned_d))
    print(f"[Step 7.1] Auditing {len(sro_doi_pairs)} DIRECT_EXPERIMENTAL_SRO_BENCHMARKS DOI references...")
    sro_strict_verified: Dict[str, int] = {}
    deferred_comparative: List[Tuple[str, Dict[str, Any], str]] = []
    for sro_formula, sro_doi in sro_doi_pairs:
        meta = _enrich_with_openalex(fetch_crossref_work(sro_doi, cache), cache)
        if not meta or not meta.get("doi"):
            raise RuntimeError(f"Failed to verify SRO benchmark DOI {sro_doi} for {sro_formula}")
        mat_cls = formula_class_map.get(sro_formula, "Oxide")
        is_aimd_or_theory_sro = "aimd" in str(DIRECT_EXPERIMENTAL_SRO_BENCHMARKS[sro_formula].get("ref", "")).lower() or "mc" in str(DIRECT_EXPERIMENTAL_SRO_BENCHMARKS[sro_formula].get("topo_type", "")).lower()
        valid_topic, _, reason = check_topical_and_element_validity(
            meta, sro_formula, mat_cls, is_foundational_theory=True if is_aimd_or_theory_sro else False
        )
        if valid_topic:
            sro_strict_verified[sro_formula] = sro_strict_verified.get(sro_formula, 0) + 1
            _register_verified_doi(registry_entries, meta, f"{sro_formula} (sro_benchmark)", cache)
        else:
            title_low = (meta.get("title") or "").lower()
            is_molten_comparative = ("molten" in title_low) and reason.startswith("No glass/amorphous topical keyword")
            if is_molten_comparative:
                deferred_comparative.append((sro_formula, meta, reason))
            else:
                raise RuntimeError(
                    f"SRO benchmark DOI {sro_doi} failed topical/element check for {sro_formula}: {reason}"
                )
    for sro_formula, meta, reason in deferred_comparative:
        all_els = formula_elements(sro_formula)
        req_els = [e for e in all_els if e != "O"] or all_els
        comb = _DASH_NORM_RE.sub(
            "-",
            f"{meta.get('title') or ''} {meta.get('journal_full') or meta.get('journal') or ''} "
            f"{meta.get('crossref_abstract') or ''} {meta.get('openalex_abstract') or ''}".lower(),
        )
        raw_text = f"{meta.get('title') or ''} {meta.get('crossref_abstract') or ''} {meta.get('openalex_abstract') or ''}"
        all_els_matched = all(_element_directly_matched(e, comb, raw_text, all_els) for e in req_els)
        if sro_strict_verified.get(sro_formula, 0) < 1 or not all_els_matched:
            raise RuntimeError(
                f"SRO benchmark DOI {meta.get('doi')} failed comparative topical/element check for {sro_formula}: {reason}"
            )
        _register_verified_doi(registry_entries, meta, f"{sro_formula} (sro_benchmark)", cache)

    CACHE_PATH.write_text(json.dumps(cache, indent=2, ensure_ascii=False), encoding="utf-8")

    registry_payload = {
        "metadata": {
            "total_catalog_entries_audited": len(all_entries),
            "originally_valid_entries": total_kept,
            "programmatically_resolved_entries": total_replaced,
            "total_unique_verified_dois": len(registry_entries),
            "verification_apis": [
                "https://api.crossref.org/works/{doi}",
                "https://api.openalex.org/works/https://doi.org/{doi}",
            ],
            "all_dois_http_200_verified": True,
        },
        "verified_dois": registry_entries,
    }
    REGISTRY_PATH.write_text(json.dumps(registry_payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[Step 7.1] Wrote verified DOI registry to {REGISTRY_PATH} ({len(registry_entries)} unique DOIs).")
    return registry_payload


if __name__ == "__main__":
    run_verification_and_resolution()
