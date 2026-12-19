import pandas as pd

from winteromics.popfreq import parse_vep, vcf_string


def test_vcf_string_left_anchors_insertions_and_deletions():
    # PTEN A6 at chr10:[89720811, 89720817), anchor T at 1-based 89720811
    assert vcf_string("chr10", 89720811, "T", "A", 1) == "10 89720811 . T TA . . ."
    assert vcf_string("chr4", 55144123, "C", "G", -2) == "4 55144123 . CGG C . . ."


def test_parse_vep_takes_gnomad_af_of_the_matching_run_allele():
    resp = [{
        "input": "10 89720811 . T TA . . .",
        "most_severe_consequence": "frameshift_variant",
        "colocated_variants": [{"id": "rs1", "allele_string": "AAAAAA/AAAAA/AAAAAAA",
                                "clin_sig": ["pathogenic"],
                                "frequencies": {"AAAAAAA": {"gnomade": 0.002, "gnomadg": 0.001},
                                                "AAAAA": {"gnomade": 0.3}}}],
    }]
    out = parse_vep(resp, {"10 89720811 . T TA . . .": ("A", 6, 1)})
    row = out.iloc[0]
    assert row["dbsnp_id"] == "rs1" and row["clin_sig"] == "pathogenic"
    assert row["consequence"] == "frameshift_variant"
    assert row["population_af"] == 0.002


def test_parse_vep_without_frequencies_gives_nan():
    resp = [{"input": "1 5 . C CA . . .", "most_severe_consequence": "frameshift_variant"}]
    out = parse_vep(resp, {"1 5 . C CA . . .": ("A", 4, 1)})
    assert pd.isna(out.iloc[0]["population_af"]) and out.iloc[0]["dbsnp_id"] == ""
