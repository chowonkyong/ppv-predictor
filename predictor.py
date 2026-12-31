"""PPV strain predictor core. Standard library only.

Canonical 6-mer centroid model trained on 581 high-confidence PPV ORF
sequences (D 336, M 139, T 58, C 28, W 20). Extended 2026-12-31 with
nearest reference genomes, gene-wise amino-acid variants, ORF
completeness, country similarity and an explicit open-set reject flag.
Host and country outputs are auxiliary archive-similarity scores, not
origin or host determination.
"""
import csv, glob, gzip, json, math, os

BASE = os.path.dirname(os.path.abspath(__file__))
MODEL = json.load(open(os.path.join(BASE, "model.json")))
IDX = {k: i for i, k in enumerate(MODEL["kmers"])}
COMP = str.maketrans("ACGT", "TGCA")

# Open-set reject thresholds: 1st percentiles of margin and top cosine
# over the 581-genome training cohort under this model. The manuscript
# leave-one-strain-out analysis used the same combined rule form
# (reject when either score is below its threshold) and rejected
# 581/581 held-out genomes. Applied only to inputs >= 6,000 nt.
REJECT_MARGIN = 0.0107
REJECT_TOP_COSINE = 0.9867

REFERENCE_ACCESSION = "LC375092.1"  # PPV-D, Prunus mume, Japan, 2009
ORF_LENGTH = 9423  # modal cohort ORF length (528/581)
# Approximate polyprotein gene boundaries, amino acids (manuscript
# gene diversity analysis): cumulative lengths below.
_GENES_AA = [("P1", 308), ("HC-Pro", 457), ("P3", 346), ("6K1", 52),
             ("CI", 643), ("6K2", 53), ("VPg", 192), ("NIa-Pro", 243),
             ("NIb", 517), ("CP", 330)]
GENES = []
_pos = 1
for _name, _aa in _GENES_AA:
    GENES.append((_name, _pos, _pos + _aa * 3 - 1))
    _pos += _aa * 3

_CODON = {}
for _i, _aa in enumerate(
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"):
    _b = "TCAG"
    _CODON[_b[_i // 16] + _b[(_i // 4) % 4] + _b[_i % 4]] = _aa


def clean(text):
    # Ambiguity codes become N (length preserved, frame kept); other
    # characters are dropped.
    s = "".join(l for l in text.splitlines()
                if not l.startswith(">")).upper().replace("U", "T")
    return "".join(c if c in "ACGT" else "N" for c in s
                   if c.isalpha())


def _canon(k):
    r = k.translate(COMP)[::-1]
    return k if k < r else r


def feats(s):
    v = [0.0] * len(MODEL["kmers"])
    n = 0
    for i in range(len(s) - 5):
        k = s[i:i + 6]
        if "N" in k:
            continue
        j = IDX.get(_canon(k))
        if j is not None:
            v[j] += 1
            n += 1
    if not n:
        return v
    v = [math.sqrt(x / n) for x in v]
    norm = math.sqrt(sum(x * x for x in v)) or 1.0
    return [x / norm for x in v]


def scores(s, centroids):
    v = feats(s)
    return {lab: sum(a * b for a, b in zip(v, c))
            for lab, c in centroids.items()}


def softmax(sc, temp=0.02):
    m = max(sc.values())
    e = {k: math.exp((v - m) / temp) for k, v in sc.items()}
    t = sum(e.values())
    return {k: v / t for k, v in e.items()}


def ancestry(s, windows=12):
    w = len(s) // windows
    pat, detail = [], []
    for i in range(windows):
        sc = scores(s[i * w:(i + 1) * w], MODEL["strain_centroids"])
        lab = max(sc, key=sc.get)
        pat.append(lab)
        detail.append(round(sc[lab], 3))
    return pat, detail


def _rc(s):
    return s.translate(COMP)[::-1]


def primer_check(s, primer):
    best, pos = 99, -1
    for t in (s, _rc(s)):
        for i in range(len(t) - len(primer) + 1):
            mm = sum(1 for a, b in zip(t[i:i + len(primer)], primer)
                     if a != b)
            if mm < best:
                best, pos = mm, i + 1
    return {"mismatches": best, "position": pos}


# --- Reference cohort (581 genomes, split text FASTA) ---
_REFERENCE = None


def _load_reference():
    global _REFERENCE
    if _REFERENCE is not None:
        return _REFERENCE
    seq_paths = sorted(glob.glob(os.path.join(BASE, "reference_orfs_*.fasta")))
    if not seq_paths:
        single = os.path.join(BASE, "reference_orfs.fasta")
        if not os.path.exists(single):
            single = os.path.join(BASE, "reference_orfs.fasta.gz")
        seq_paths = [single]
    meta_path = os.path.join(BASE, "reference_metadata.tsv")
    if not (all(os.path.exists(p) for p in seq_paths)
            and os.path.exists(meta_path)):
        _REFERENCE = []
        return _REFERENCE
    meta = {}
    with open(meta_path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            meta[row["accession"]] = row
    records = []
    for seq_path in seq_paths:
        name, buf = None, []
        opener = gzip.open if seq_path.endswith(".gz") else open
        with opener(seq_path, "rt", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if line.startswith(">"):
                    if name:
                        records.append((name, "".join(buf)))
                    name, buf = line[1:].split()[0], []
                elif line:
                    buf.append(line.upper())
        if name:
            records.append((name, "".join(buf)))
    out = []
    for accession, seq in records:
        m = meta.get(accession, {})
        out.append({"accession": accession, "sequence": seq,
                    "strain": m.get("strain", ""),
                    "host_group": m.get("host_group", ""),
                    "host": m.get("host", ""),
                    "country": (m.get("country") or "").strip(),
                    "year": m.get("year", ""), "feats": feats(seq)})
    _REFERENCE = out
    return out


def _identity_best_offset(s, ref):
    """Ungapped identity maximised over offsets -60..+60 nt."""
    best, best_n = 0.0, 0
    for off in range(-60, 61):
        a, b = s[max(0, off):], ref[max(0, -off):]
        n = min(len(a), len(b))
        if n < 1000:
            continue
        compared = [(x, y) for x, y in zip(a[:n], b[:n])
                    if x in "ACGT" and y in "ACGT"]
        if len(compared) < 1000:
            continue
        ident = sum(1 for x, y in compared if x == y) / len(compared)
        if ident > best:
            best, best_n = ident, len(compared)
    return best, best_n


def nearest_genomes(s, top=5):
    """Rank cohort genomes by k-mer cosine, report best-offset ungapped
    identity for the top hits."""
    refs = _load_reference()
    if not refs:
        return []
    v = feats(s)
    scored = sorted(refs,
                    key=lambda r: -sum(a * b for a, b in zip(v, r["feats"])))
    out = []
    for r in scored[:top]:
        cosine = sum(a * b for a, b in zip(v, r["feats"]))
        identity, compared = _identity_best_offset(s, r["sequence"])
        out.append({"accession": r["accession"], "strain": r["strain"],
                    "country": r["country"] or "unknown",
                    "host": r["host"], "host_group": r["host_group"],
                    "kmer_cosine": round(cosine, 4),
                    "identity_pct": round(identity * 100, 2),
                    "identity_best_offset": round(identity, 4),
                    "compared_nt": compared})
    return out


def country_similarity(s, top=5, min_n=3):
    """Cosine to the mean k-mer profile of each country group (n>=3).
    Similarity only; not an origin claim."""
    refs = _load_reference()
    if not refs:
        return []
    groups = {}
    for r in refs:
        if r["country"]:
            groups.setdefault(r["country"], []).append(r["feats"])
    v = feats(s)
    out = []
    for country, vecs in groups.items():
        if len(vecs) < min_n:
            continue
        centroid = [sum(vec[i] for vec in vecs) / len(vecs)
                    for i in range(len(v))]
        norm = math.sqrt(sum(x * x for x in centroid)) or 1.0
        cosine = sum(a * b for a, b in zip(v, centroid)) / norm
        out.append({"country": country, "n": len(vecs),
                    "centroid_cosine": round(cosine, 4)})
    return sorted(out, key=lambda x: -x["centroid_cosine"])[:top]


def _translate(s):
    return "".join(_CODON.get(s[i:i + 3], "X")
                   for i in range(0, len(s) - 2, 3))


def aa_variants(s):
    """Amino-acid differences from the PPV-D cohort reference, by gene.
    Position-wise comparison without alignment; assumes the query
    starts at ORF position 1."""
    refs = _load_reference()
    ref = next((r for r in refs
                if r["accession"] == REFERENCE_ACCESSION), None)
    if ref is None:
        return None
    query_aa, ref_aa = _translate(s), _translate(ref["sequence"])
    genes, total = [], 0
    for name, start, end in GENES:
        a0, a1 = (start - 1) // 3, end // 3
        variants = []
        for pos in range(a0, min(a1, len(query_aa), len(ref_aa))):
            if (query_aa[pos] != ref_aa[pos]
                    and "X" not in (query_aa[pos], ref_aa[pos])):
                variants.append(f"{ref_aa[pos]}{pos - a0 + 1}{query_aa[pos]}")
        genes.append({"gene": name, "variant_count": len(variants),
                      "variants": variants})
        total += len(variants)
    return {"reference_accession": REFERENCE_ACCESSION,
            "reference_strain": ref["strain"],
            "reference_country": ref["country"],
            "reference_host": ref["host"],
            "compared_aa": min(len(query_aa), len(ref_aa)),
            "query_length": len(s),
            "reference_length": len(ref["sequence"]),
            "length_difference": len(s) - len(ref["sequence"]),
            "total_variants": total, "genes": genes,
            "note": "Position-wise comparison without alignment; assumes "
                    "the query starts at ORF position 1. Indels shift "
                    "downstream positions and inflate counts, especially "
                    "when the query length differs from the reference "
                    "(common for PPV-C and PPV-W); treat downstream "
                    "gene counts as upper bounds in that case."}


def completeness(s):
    """ORF completeness check in frame 1."""
    codons = [s[i:i + 3] for i in range(0, len(s) - 2, 3)]
    internal_stops = sum(1 for c in codons[:-1]
                         if c in ("TAA", "TAG", "TGA"))
    start_ok = s[:3] == "ATG"
    stop_ok = bool(codons) and codons[-1] in ("TAA", "TAG", "TGA")
    if len(s) >= ORF_LENGTH - 60 and start_ok and internal_stops == 0:
        verdict = "complete ORF"
    elif len(s) >= 6000 and internal_stops == 0:
        verdict = "near-complete, check termini"
    elif internal_stops > 0:
        verdict = ("internal stop codons in frame 1 "
                   "(fragment, frameshift or non-ORF input)")
    else:
        verdict = "fragment"
    return {"length": len(s), "expected_orf_length": ORF_LENGTH,
            "length_pct_of_orf": round(len(s) / ORF_LENGTH * 100, 1),
            "start_codon": s[:3], "start_codon_ok": start_ok,
            "terminal_codon": codons[-1] if codons else "",
            "terminal_stop_ok": stop_ok,
            "internal_stop_codons": internal_stops, "verdict": verdict}


def predict(text):
    s = clean(text)
    if len(s) < 200:
        return {"error": "Sequence too short: at least 200 nt are required.",
                "length": len(s)}
    cs = scores(s, MODEL["strain_centroids"])
    ranked = sorted(cs, key=cs.get, reverse=True)
    hs = scores(s, MODEL["host_centroids"])
    ks = scores(s, MODEL["country_centroids"])
    margin = cs[ranked[0]] - cs[ranked[1]]
    top_cosine = cs[ranked[0]]
    if len(s) >= 6000:
        reasons = []
        if margin < REJECT_MARGIN:
            reasons.append(f"margin {margin:.4f} below {REJECT_MARGIN}")
        if top_cosine < REJECT_TOP_COSINE:
            reasons.append(
                f"top cosine {top_cosine:.4f} below {REJECT_TOP_COSINE}")
        open_set = {"assessed": True, "reject": bool(reasons),
                    "reasons": reasons,
                    "margin_threshold": REJECT_MARGIN,
                    "top_cosine_threshold": REJECT_TOP_COSINE,
                    "note": "Combined margin and top-cosine rule; "
                            "thresholds are 1st percentiles of the "
                            "581-genome training cohort. A reject flag "
                            "means the genome may belong to a strain "
                            "outside D/M/T/C/W or may not be PPV; "
                            "confirm by phylogenetic analysis."}
    else:
        open_set = {"assessed": False, "reject": None, "reasons": [],
                    "note": "Open-set reject is assessed only for "
                            "inputs of at least 6,000 nt."}
    r = {"length": len(s), "prediction": ranked[0],
         "centroid_cosine": cs, "margin": margin,
         "top_cosine": top_cosine,
         "open_set_reject": open_set,
         "low_similarity_warning": top_cosine < 0.55,
         "reliability": ("full-length range" if len(s) >= 6000 else
                         "fragment, provisional" if len(s) >= 700
                         else "short fragment, provisional"),
         "host_auxiliary": {
             "scores": hs, "softmax_uncalibrated": softmax(hs),
             "warning": "Archive similarity only. Country-held-out "
                        "balanced accuracy was 0.509 (centroid) and "
                        "0.265 (1NN); do not use as host determination."},
         "country_auxiliary": {
             "scores": ks, "softmax_uncalibrated": softmax(ks),
             "warning": "Archive similarity only. Period holdout "
                        "balanced accuracy was about 0.70; do not use "
                        "as origin determination."},
         "primer_forward": primer_check(s, MODEL["primers"]["forward"]),
         "primer_reverse": primer_check(
             s, _rc(MODEL["primers"]["reverse"]))}
    if len(s) >= 6000:
        pat, detail = ancestry(s)
        r["ancestry_pattern_12win"] = pat
        r["ancestry_cosine"] = detail
        minority = len(pat) - max(pat.count(x) for x in set(pat))
        r["mosaic_candidate"] = minority >= 3
    r["completeness"] = completeness(s)
    r["nearest_genomes"] = nearest_genomes(s)
    r["nearest_references"] = r["nearest_genomes"]  # earlier field name
    r["country_similarity"] = country_similarity(s)
    r["aa_variants"] = aa_variants(s)
    return r


def parse_fasta(text):
    records, name, buf = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None or buf:
                records.append((name or "query", "\n".join(buf)))
            name, buf = line[1:].strip() or "query", []
        elif line:
            buf.append(line)
    if name is not None or buf:
        records.append((name or "query", "\n".join(buf)))
    return records or [("query", "")]


def predict_records(text):
    return [{"name": name, **predict(seq)}
            for name, seq in parse_fasta(text)]


if __name__ == "__main__":
    import sys
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else sys.stdin.read()
    res = predict_records(text)
    print(json.dumps(res[0] if len(res) == 1 else res, indent=2))
