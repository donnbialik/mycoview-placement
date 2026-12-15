"""Where a sequenced specimen was collected: country, region and year, from what each source records.

Used by scripts/export_tree_review.py so the reviewer tree viewer can say where the specimens in a clade come from.

  GenBank  /country (geo_loc_name), e.g. "China: Zhejiang" -> country China, region Zhejiang; /collection_date -> year
  iNat     the observation's place text ("Haliburton, CA-ON, CA", "Brown County, IN") -> country and state or
           province when the text names them; observed_on -> year
  UNITE    the representative sequence's "area" (a country)

Only the country and the first-level region are kept, never the rest of a place text: an iNat place text can be a
street address, and the viewer does not need it. A place text that names no country we recognise gives no country
(it is not guessed): about 1 in 20 iNat records, mostly park names typed by hand.
"""
from __future__ import annotations

import re

# GenBank spells countries the INSDC way ("USA", "Viet Nam"); everything is normalised to that spelling.
ALIASES = {
    "us": "USA", "usa": "USA", "united states": "USA", "united states of america": "USA", "u.s.a.": "USA",
    "uk": "United Kingdom", "gb": "United Kingdom", "great britain": "United Kingdom", "england": "United Kingdom",
    "scotland": "United Kingdom", "wales": "United Kingdom", "northern ireland": "United Kingdom",
    "nederland": "Netherlands", "the netherlands": "Netherlands", "brasil": "Brazil", "méxico": "Mexico",
    "deutschland": "Germany", "españa": "Spain", "italia": "Italy", "česko": "Czech Republic", "czechia": "Czech Republic",
    "россия": "Russia", "russian federation": "Russia", "korea": "South Korea", "republic of korea": "South Korea",
    "vietnam": "Viet Nam", "türkiye": "Turkey", "aotearoa": "New Zealand", "prc": "China",
    # UNITE cuts country names at 20 characters
    "congo, the democrati": "Democratic Republic of the Congo", "iran, islamic republ": "Iran",
    "korea, republic of": "South Korea", "lao people's democra": "Laos", "micronesia, federate": "Micronesia",
    "micronesia, federated states of": "Micronesia", "sao tome and princip": "Sao Tome and Principe",
    "taiwan, republic of": "Taiwan", "tanzania, united rep": "Tanzania", "virgin islands, brit": "British Virgin Islands",
}
NOT_A_PLACE = {"not collected", "missing", "not applicable", "unknown", "not provided", "na", "n/a"}
# ISO 3166 two-letter codes iNat puts at the end of a place text. Codes not listed stay unrecognised (no country).
ISO2 = {
    "AR": "Argentina", "AT": "Austria", "AU": "Australia", "BE": "Belgium", "BO": "Bolivia", "BR": "Brazil",
    "CA": "Canada", "CH": "Switzerland", "CL": "Chile", "CN": "China", "CO": "Colombia", "CR": "Costa Rica",
    "CZ": "Czech Republic", "DE": "Germany", "DK": "Denmark", "EC": "Ecuador", "EE": "Estonia", "ES": "Spain",
    "FI": "Finland", "FR": "France", "GB": "United Kingdom", "GR": "Greece", "GT": "Guatemala", "HU": "Hungary",
    "ID": "Indonesia", "IE": "Ireland", "IL": "Israel", "IN": "India", "IT": "Italy", "JM": "Jamaica", "JP": "Japan",
    "KE": "Kenya", "KR": "South Korea", "LT": "Lithuania", "LV": "Latvia", "MX": "Mexico", "MY": "Malaysia",
    "NL": "Netherlands", "NO": "Norway", "NZ": "New Zealand", "PA": "Panama", "PE": "Peru", "PH": "Philippines",
    "PK": "Pakistan", "PL": "Poland", "PR": "Puerto Rico", "PT": "Portugal", "RO": "Romania", "RU": "Russia",
    "SE": "Sweden", "SI": "Slovenia", "SK": "Slovakia", "TH": "Thailand", "TR": "Turkey", "TW": "Taiwan",
    "UA": "Ukraine", "US": "USA", "UY": "Uruguay", "VE": "Venezuela", "VN": "Viet Nam", "ZA": "South Africa",
}
US_STATES = {
    "AL": "Alabama", "AK": "Alaska", "AZ": "Arizona", "AR": "Arkansas", "CA": "California", "CO": "Colorado",
    "CT": "Connecticut", "DE": "Delaware", "DC": "District of Columbia", "FL": "Florida", "GA": "Georgia",
    "HI": "Hawaii", "ID": "Idaho", "IL": "Illinois", "IN": "Indiana", "IA": "Iowa", "KS": "Kansas", "KY": "Kentucky",
    "LA": "Louisiana", "ME": "Maine", "MD": "Maryland", "MA": "Massachusetts", "MI": "Michigan", "MN": "Minnesota",
    "MS": "Mississippi", "MO": "Missouri", "MT": "Montana", "NE": "Nebraska", "NV": "Nevada", "NH": "New Hampshire",
    "NJ": "New Jersey", "NM": "New Mexico", "NY": "New York", "NC": "North Carolina", "ND": "North Dakota",
    "OH": "Ohio", "OK": "Oklahoma", "OR": "Oregon", "PA": "Pennsylvania", "RI": "Rhode Island", "SC": "South Carolina",
    "SD": "South Dakota", "TN": "Tennessee", "TX": "Texas", "UT": "Utah", "VT": "Vermont", "VA": "Virginia",
    "WA": "Washington", "WV": "West Virginia", "WI": "Wisconsin", "WY": "Wyoming",
}
CA_PROVINCES = {
    "AB": "Alberta", "BC": "British Columbia", "MB": "Manitoba", "NB": "New Brunswick", "NL": "Newfoundland and Labrador",
    "NS": "Nova Scotia", "NT": "Northwest Territories", "NU": "Nunavut", "ON": "Ontario", "PE": "Prince Edward Island",
    "QC": "Quebec", "SK": "Saskatchewan", "YT": "Yukon",
}
_STATE_NAMES = {v.lower(): v for v in US_STATES.values()}
_PROVINCE_NAMES = {v.lower(): v for v in CA_PROVINCES.values()}
_COUNTRY_NAMES = {v.lower(): v for v in ISO2.values()} | {k: v for k, v in ALIASES.items()}
_ZIP = re.compile(r"\b\d{5}(?:-\d{4})?\b")


def country_name(text: str) -> str:
    """A country spelled as GenBank spells it, or "" when the text is not a country we recognise."""
    t = (text or "").strip()
    if not t:
        return ""
    if t.lower() in _COUNTRY_NAMES:
        return _COUNTRY_NAMES[t.lower()]
    return ""


def year_of(date: str) -> str:
    m = re.search(r"\b(1[89]\d\d|20\d\d)\b", date or "")
    return m.group(1) if m else ""


def genbank_origin(country_field: str, collection_date: str = "") -> dict:
    """GenBank /country: "Country" or "Country: region, locality". Keeps the country and the first part of the rest."""
    c = (country_field or "").strip()
    if not c:
        y = year_of(collection_date)
        return {"year": y} if y else {}
    country, _, rest = c.partition(":")
    country = country.strip()
    if country.lower() in NOT_A_PLACE:
        y = year_of(collection_date)
        return {"year": y} if y else {}
    country = _COUNTRY_NAMES.get(country.lower(), country)
    region = re.split(r"[,;]", rest)[0].strip() if rest else ""
    if country == "USA" and region.upper() in US_STATES:
        region = US_STATES[region.upper()]
    elif country == "Canada" and region.upper() in CA_PROVINCES:
        region = CA_PROVINCES[region.upper()]
    return {k: v for k, v in (("country", country), ("region", region), ("year", year_of(collection_date))) if v}


def inat_origin(place: str, observed_on: str = "") -> dict:
    """iNat place text -> country and state/province when it names them; nothing is guessed from a bare place name."""
    parts = [p.strip() for p in (place or "").split(",") if p.strip()]
    country = region = ""
    if parts:
        last = parts[-1]
        prev = parts[-2] if len(parts) > 1 else ""
        sub = re.fullmatch(r"([A-Z]{2})-([A-Z0-9]{1,3})", prev)          # iNat's "CA-ON, CA" form
        if re.fullmatch(r"[A-Z]{2}", last):
            if last == "CA":
                # iNat writes Canada as "CA"; a hand-typed "..., CA" after a city means California.
                prov = sub.group(2) if sub and sub.group(1) == "CA" else prev.upper()
                if prov in CA_PROVINCES or prev.lower() in _PROVINCE_NAMES:
                    country, region = "Canada", CA_PROVINCES.get(prov) or _PROVINCE_NAMES.get(prev.lower(), "")
                elif any(p.upper() == "US" or p.upper() == "USA" for p in parts) or _ZIP.search(place or ""):
                    country, region = "USA", "California"
                else:
                    country = "Canada"
            elif last in US_STATES and not sub and (last not in ISO2 or _ZIP.search(place or "")
                                                    or any(p.upper() in ("US", "USA") for p in parts)
                                                    or len(parts) <= 2):
                # "Ricketts Glen State Park, PA", "Brown County, IN": a US state, not Panama or India
                country, region = "USA", US_STATES[last]
            elif last in ISO2:
                country = ISO2[last]
                if last == "US" and re.fullmatch(r"[A-Z]{2}", prev) and prev in US_STATES:
                    region = US_STATES[prev]
                elif last == "US" and prev.lower() in _STATE_NAMES:
                    region = _STATE_NAMES[prev.lower()]
                elif sub and sub.group(1) == last and last == "US" and sub.group(2) in US_STATES:
                    region = US_STATES[sub.group(2)]
        else:
            country = country_name(re.sub(_ZIP, "", last).strip())
            if not country:
                bare = re.sub(_ZIP, "", last).strip()
                if bare.lower() in _STATE_NAMES:
                    country, region = "USA", _STATE_NAMES[bare.lower()]
                elif bare.lower() in _PROVINCE_NAMES:
                    country, region = "Canada", _PROVINCE_NAMES[bare.lower()]
            elif country == "USA" and prev:
                st = re.sub(_ZIP, "", prev).strip()
                region = US_STATES.get(st.upper(), "") if len(st) == 2 else _STATE_NAMES.get(st.lower(), "")
            elif country == "Canada" and prev:
                st = prev.strip()
                region = CA_PROVINCES.get(st.upper(), "") if len(st) == 2 else _PROVINCE_NAMES.get(st.lower(), "")
    return {k: v for k, v in (("country", country), ("region", region), ("year", year_of(observed_on))) if v}


def origins_from_sources(sources: dict) -> dict[str, dict]:
    """seq_id (genbank:ACC, inat:ID, unite:UDB...) -> {country, region, year} from one raw sources_*.json snapshot."""
    out: dict[str, dict] = {}
    for g in [*sources.get("genbank", []), *sources.get("genbank_extra", []), *sources.get("genbank_outgroup", [])]:
        o = genbank_origin(g.get("country", ""), g.get("collection_date", ""))
        if o:
            out[f"genbank:{g['acc']}"] = o
            out.setdefault(f"genbank:{g['acc'].split('.')[0]}", o)
    inat = sources.get("inat", [])
    if isinstance(inat, dict):                       # multi-locus snapshot: {"<taxon>|<field>": [observations]}
        inat = [o for group in inat.values() for o in group]
    for o in inat:
        if not isinstance(o, dict) or "id" not in o:
            continue
        r = inat_origin(o.get("place", ""), o.get("observed_on", ""))
        if r:
            out[f"inat:{o['id']}"] = r
    for sh in sources.get("unite", []):
        for rep in sh.get("reps", []):
            c = (rep.get("area") or "").strip()
            if c and c.lower() not in NOT_A_PLACE:
                out[f"unite:{rep['acc']}"] = {"country": _COUNTRY_NAMES.get(c.lower(), c)}
    return out


INAT_IN_NOTE = re.compile(r"inaturalist\.org/observations/(\d+)")


def origin_of(seq_id: str, origins: dict, note: str = "", records: str = "") -> dict:
    """The origin of one tree tip: its own record, else another record of the same specimen (a multi-locus tip's
    other loci, or the iNat observation a GenBank record cites)."""
    o = origins.get(seq_id) or {}
    if o.get("country"):
        return o
    alts = []
    for r in (records or "").split(";"):
        rec = r.split(":", 1)[1].strip() if ":" in r else ""
        if rec:
            alts.append(rec if ":" in rec else f"genbank:{rec}")
    alts += [f"inat:{i}" for i in INAT_IN_NOTE.findall(note or "")]
    for a in alts:
        if (origins.get(a) or {}).get("country"):
            return {**origins[a], **({"year": o["year"]} if o.get("year") else {})}
    return o
