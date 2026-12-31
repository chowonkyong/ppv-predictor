import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from predictor import MODEL, predict, predict_records

def test_examples():
    for lab, ex in MODEL["examples"].items():
        r = predict(ex["sequence"])
        assert r["prediction"] == lab, (lab, r["prediction"])
        assert r["nearest_genomes"][0]["accession"] == ex["accession"]

def test_fragment_and_short():
    ex = MODEL["examples"]["D"]["sequence"]
    assert predict(ex[:1000])["prediction"] == "D"
    assert "error" in predict("ACGT" * 10)

def test_multi():
    text = open(os.path.join(os.path.dirname(__file__), "..",
                             "examples", "example_sequences.fasta")).read()
    assert len(predict_records(text)) == 5

def test_extended_fields():
    ex = MODEL["examples"]["D"]
    r = predict(ex["sequence"])
    assert r["completeness"]["verdict"] == "complete ORF", r["completeness"]
    assert len(r["nearest_genomes"]) == 5
    assert r["nearest_genomes"][0]["identity_pct"] == 100.0
    assert len(r["country_similarity"]) == 5
    assert r["aa_variants"]["total_variants"] == 0  # D example is the reference
    assert len(r["aa_variants"]["genes"]) == 10
    assert r["open_set_reject"]["assessed"] is True
    assert r["open_set_reject"]["reject"] is False

def test_open_set_reject_on_non_ppv():
    # Random-ish non-PPV sequence of full length should be flagged.
    import random
    rng = random.Random(42)
    s = "".join(rng.choice("ACGT") for _ in range(9423))
    r = predict(s)
    assert r["open_set_reject"]["reject"] is True, r["open_set_reject"]

if __name__ == "__main__":
    test_examples(); test_fragment_and_short(); test_multi()
    test_extended_fields(); test_open_set_reject_on_non_ppv()
    print("all tests passed")
