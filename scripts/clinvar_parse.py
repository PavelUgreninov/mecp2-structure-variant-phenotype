"""Parsing of ClinVar E-utilities records (esummary JSON) for MECP2."""
import re

MANE = "NM_001110792.2"   # MANE Select, MeCP2_e1
TITLE = re.compile(r"^(?P<tx>N[MR]_\d+\.\d+)\((?P<gene>[^)]+)\):(?P<c>c\.\S+)(?: \((?P<p>p\.[^)]+)\))?")
PROT = re.compile(r"^p\.(?P<ref>[A-Z][a-z]{2})(?P<pos>\d+)(?:_(?P<ref2>[A-Z][a-z]{2})(?P<pos2>\d+))?(?P<rest>.*)$")
STARS = {"practice guideline": 4, "reviewed by expert panel": 3,
         "criteria provided, multiple submitters, no conflicts": 2,
         "criteria provided, single submitter": 1,
         "criteria provided, conflicting classifications": 1,
         "no assertion criteria provided": 0, "no classification provided": 0,
         "no classifications from unflagged records": 0}
P_LP = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
SHORT = {"Pathogenic": "P", "Likely pathogenic": "LP", "Pathogenic/Likely pathogenic": "P/LP"}
THREE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
         "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
         "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*"}


def vtype(rest):
    if rest == "Ter":
        return "nonsense"
    if "fs" in rest:
        return "frameshift"
    if rest == "=":
        return "synonymous"
    if re.fullmatch(r"[A-Z][a-z]{2}", rest):
        return "missense"
    if rest.startswith(("del", "dup", "ins")):
        return "in-frame indel"
    return "other"


def parse_title(title):
    """Transcript, c. and p. change of a ClinVar title; positions are e1 when on_mane."""
    m = TITLE.match(title or "")
    if not m:
        return None
    out = dict(tx=m["tx"], on_mane=m["tx"] == MANE, c=m["c"], p=m["p"], pos=None, end=None, type=None)
    if m["p"]:
        q = PROT.match(m["p"])
        if q:
            out.update(pos=int(q["pos"]), end=int(q["pos2"] or q["pos"]), ref=q["ref"], type=vtype(q["rest"]))
    return out


def classification(rec):
    gc = rec.get("germline_classification") or {}
    desc = (gc.get("description") or "").strip()
    rs = (gc.get("review_status") or "").strip()
    return desc, rs, STARS.get(rs, 0)


def is_plp(desc):
    return desc.split(";")[0].strip() in P_LP


def one_letter(p):
    """p.Arg145Cys -> R145C; p.Tyr153Ter -> Y153*; p.Gly281fs -> G281fs."""
    q = PROT.match(p or "")
    if not q:
        return p
    rest = q["rest"]
    alt = THREE.get(rest, rest if "fs" not in rest else "fs")
    if q["pos2"]:
        return f"{THREE[q['ref']]}{q['pos']}_{THREE[q['ref2']]}{q['pos2']}{rest}"
    return f"{THREE[q['ref']]}{q['pos']}{alt}"


def legacy_e2(p):
    """The same change in e2 (legacy Rett) numbering, e.g. p.Arg145Cys -> p.Arg133Cys."""
    q = PROT.match(p or "")
    if not q or int(q["pos"]) < 22:
        return None
    s = f"p.{q['ref']}{int(q['pos']) - 12}"
    if q["pos2"]:
        s += f"_{q['ref2']}{int(q['pos2']) - 12}"
    rest = re.sub(r"(?<=[A-Z][a-z]{2})(\d+)", lambda x: str(int(x.group(1)) - 12), q["rest"]) \
        if q["rest"].startswith(("del", "dup", "ins")) else q["rest"]
    return s + rest


def dbsnp(rec):
    for v in rec.get("variation_set", []):
        for x in v.get("variation_xrefs", []):
            if x.get("db_source") == "dbSNP":
                return "rs" + x["db_id"]
    return ""
