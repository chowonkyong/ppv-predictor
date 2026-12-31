"""PPV Strain Predictor - Streamlit app.
Run locally: streamlit run app.py
Deploy: Streamlit Community Cloud (main file: app.py)
"""
import csv, io, json
import streamlit as st
from predictor import MODEL, predict_records

LABELS = MODEL["strain_labels"]
st.set_page_config(page_title="PPV Strain Predictor", layout="wide")
st.title("PPV Strain Predictor")
st.markdown(
    "Strain assignment (D, M, T, C, W) for *plum pox virus* from a "
    "nucleotide sequence. Training cohort: 581 high-confidence ORF "
    "sequences. Group-external validation balanced accuracy was 1.0000 "
    "for strain. An open-set reject flag marks genomes that may belong "
    "to a strain outside D/M/T/C/W. Host and country panels are "
    "auxiliary archive-similarity scores only and must not be used to "
    "determine host or origin.")
with st.sidebar:
    st.header("About")
    st.markdown(
        "**How it works.** Canonical 6-mer profile compared with one "
        "centroid per strain. No alignment or deep-learning weights are "
        "needed at run time.\n\n"
        "**Labels** are sequence-derived strain labels. The 12-window "
        "ancestry pattern flags mosaic candidates; it is not a formal "
        "recombination test. Primer check is *in silico* only.\n\n"
        "**Open-set reject.** For inputs of at least 6,000 nt, a genome "
        "is flagged when its centroid margin or top cosine falls below "
        "the 1st percentile of the training cohort. A flag means the "
        "strain assignment should not be trusted without phylogenetic "
        "confirmation.")
    st.markdown("**Training counts**\n\n" + "\n".join(
        f"- {k}: {v}"
        for k, v in MODEL["training"]["strain_counts"].items()))

example = st.selectbox("Load an example (training cohort ORF)",
                       ["(none)"] + LABELS)
default = ""
if example != "(none)":
    ex = MODEL["examples"][example]
    default = f">{ex['accession']} {example}\n{ex['sequence']}"
uploaded = st.file_uploader("Upload a FASTA file (one or more records)",
                            type=["fa", "fasta", "txt"])
text = st.text_area("Or paste PPV sequence(s) (FASTA or raw)",
                    value=default, height=220)
if uploaded is not None:
    text = uploaded.read().decode("utf-8", "ignore")

if st.button("Predict strain", type="primary") and text.strip():
    rows = []
    for r in predict_records(text):
        if "error" in r:
            st.error(f"{r['name']}: {r['error']}")
            continue
        rows.append(r)
        st.subheader(f"{r['name']} -> PPV-{r['prediction']}")
        c1, c2, c3 = st.columns(3)
        c1.metric("Length", f"{r['length']:,} nt")
        c2.metric("Centroid cosine", f"{r['top_cosine']:.3f}")
        c3.metric("Margin", f"{r['margin']:.3f}")
        st.caption(f"Reliability: {r['reliability']}")
        osr = r["open_set_reject"]
        if osr["assessed"] and osr["reject"]:
            st.error(
                "Open-set reject flag: " + "; ".join(osr["reasons"])
                + ". This genome may belong to a strain outside "
                  "D/M/T/C/W, or may not be PPV. Confirm by "
                  "phylogenetic analysis before reporting a strain.")
        elif osr["assessed"]:
            st.success("Open-set check passed (margin and top cosine "
                       "within the training cohort range).")
        if r["low_similarity_warning"]:
            st.warning("Low similarity to all PPV strain centroids. The "
                       "sequence may not be PPV, or may be divergent.")
        table = [{"Strain": k, "Centroid cosine": round(v, 3)}
                 for k, v in sorted(r["centroid_cosine"].items(),
                                    key=lambda kv: -kv[1])]
        st.dataframe(table, hide_index=True, width="stretch")
        if "ancestry_pattern_12win" in r:
            st.markdown("**Ancestry pattern (12 windows, 5' to 3')**")
            st.markdown(" ".join(f"`{w}`"
                                 for w in r["ancestry_pattern_12win"]))
            if r["mosaic_candidate"]:
                st.warning("Mosaic candidate: at least 3 windows differ "
                           "from the majority strain. Confirm with a "
                           "formal recombination test.")
        comp = r.get("completeness", {})
        if comp:
            st.markdown(
                f"**Completeness:** {comp['verdict']} "
                f"({comp['length_pct_of_orf']}% of the "
                f"{comp['expected_orf_length']:,} nt ORF, start "
                f"{comp['start_codon']}, internal stops "
                f"{comp['internal_stop_codons']}).")
        if r.get("nearest_genomes"):
            st.markdown("**Nearest reference genomes**")
            st.dataframe(
                [{"Accession": g["accession"], "Strain": g["strain"],
                  "Country": g["country"], "Host": g["host"],
                  "Identity (%)": g["identity_pct"]}
                 for g in r["nearest_genomes"]],
                hide_index=True, width="stretch")
        if r.get("country_similarity"):
            st.markdown("**Country similarity** (similarity only, "
                        "not origin)")
            st.markdown(", ".join(
                f"{c['country']} (n={c['n']}, {c['centroid_cosine']:.3f})"
                for c in r["country_similarity"]))
        av = r.get("aa_variants")
        if av:
            st.markdown(
                f"**Amino-acid variants vs {av['reference_accession']}** "
                f"(PPV-{av['reference_strain']}, "
                f"{av['reference_country']}): {av['total_variants']} "
                "total. "
                + ", ".join(f"{g['gene']} {g['variant_count']}"
                            for g in av["genes"]))
        pf, pr = r["primer_forward"], r["primer_reverse"]
        st.markdown(
            f"**CP 140 nt primer check (in silico):** forward "
            f"`{MODEL['primers']['forward']}` {pf['mismatches']} "
            f"mismatch(es) at {pf['position']}; reverse "
            f"`{MODEL['primers']['reverse']}` {pr['mismatches']} "
            f"mismatch(es) at {pr['position']}.")
        with st.expander("Auxiliary host similarity "
                         "(not host determination)"):
            st.warning(r["host_auxiliary"]["warning"])
            st.dataframe(
                [{"Host group": k, "Cosine": round(v, 3),
                  "Uncalibrated score (%)": round(
                      r["host_auxiliary"]["softmax_uncalibrated"][k] * 100, 1)}
                 for k, v in sorted(r["host_auxiliary"]["scores"].items(),
                                    key=lambda kv: -kv[1])],
                hide_index=True, width="stretch")
        with st.expander("Auxiliary country similarity "
                         "(not origin determination)"):
            st.warning(r["country_auxiliary"]["warning"])
            st.dataframe(
                [{"Country": k, "Cosine": round(v, 3),
                  "Uncalibrated score (%)": round(
                      r["country_auxiliary"]["softmax_uncalibrated"][k] * 100, 1)}
                 for k, v in sorted(
                     r["country_auxiliary"]["scores"].items(),
                     key=lambda kv: -kv[1])],
                hide_index=True, width="stretch")
        st.divider()
    if rows:
        buf = io.StringIO()
        w = csv.writer(buf, delimiter="\t")
        w.writerow(["name", "length", "prediction", "top_cosine",
                    "margin", "open_set_reject", "reliability",
                    "mosaic_candidate", "ancestry_12win",
                    "completeness_verdict", "internal_stop_codons",
                    "nearest_genomes", "country_similarity_top5",
                    "aa_variant_total_vs_reference",
                    "aa_variant_counts_by_gene"])
        for r in rows:
            w.writerow([
                r["name"], r["length"], r["prediction"],
                f"{r['top_cosine']:.4f}", f"{r['margin']:.4f}",
                r["open_set_reject"]["reject"], r["reliability"],
                r.get("mosaic_candidate", ""),
                "".join(r.get("ancestry_pattern_12win", [])),
                r.get("completeness", {}).get("verdict", ""),
                r.get("completeness", {}).get("internal_stop_codons", ""),
                "; ".join(f"{g['accession']} {g['identity_pct']}% "
                          f"{g['country']}"
                          for g in r.get("nearest_genomes", [])),
                "; ".join(f"{c['country']} {c['centroid_cosine']}"
                          for c in r.get("country_similarity", [])),
                (r.get("aa_variants") or {}).get("total_variants", ""),
                "; ".join(f"{g['gene']}={g['variant_count']}"
                          for g in (r.get("aa_variants") or {})
                          .get("genes", []))])
        d1, d2 = st.columns(2)
        d1.download_button("Download results (TSV)", buf.getvalue(),
                           file_name="ppv_predictions.tsv")
        d2.download_button("Download results (JSON)",
                           json.dumps(rows, indent=2),
                           file_name="ppv_predictions.json")
