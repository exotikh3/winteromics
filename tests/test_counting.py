import pandas as pd
import pytest

from winteromics import schemas
from winteromics.config import Thresholds

pysam = pytest.importorskip("pysam")
from winteromics.counting import count_sample, observed_run_length  # noqa: E402

# A-run of 5 at [20, 25); neighbours C (19) and G (25) differ from A.
LEFT = "ACGTACGTACGTACGTACGC"
RIGHT = "GTCAGTCAGTCAGTCAGTCA"
REF = LEFT + "AAAAA" + RIGHT
HP_START, HP_END, BASE = 20, 25, "A"
HEADER = {"HD": {"VN": "1.6", "SO": "coordinate"},
          "SQ": [{"SN": "chrT", "LN": len(REF)}],
          "RG": [{"ID": "rg", "SM": "S1", "LB": "tumor"}]}


def make_read(seq, cigar, start=0, mapq=60, name="r", flag=0):
    hdr = pysam.AlignmentHeader.from_dict(HEADER)
    r = pysam.AlignedSegment(hdr)
    r.query_name = name
    r.query_sequence = seq
    r.flag = flag
    r.reference_id = 0
    r.reference_start = start
    r.mapping_quality = mapq
    r.cigarstring = cigar
    r.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    return r


def orl(read, flank=3):
    return observed_run_length(read, HP_START, HP_END, BASE, flank)


def test_exact_match_gives_reference_length():
    assert orl(make_read(REF, f"{len(REF)}M")) == 5


def test_left_aligned_deletion_shortens_run():
    seq = LEFT + "AAAA" + RIGHT
    assert orl(make_read(seq, "20M1D24M")) == 4


@pytest.mark.parametrize("cigar", ["20M1I25M", "22M1I23M", "25M1I20M"])
def test_insertion_anywhere_in_run_lengthens_it(cigar):
    seq = LEFT + "AAAAAA" + RIGHT
    assert orl(make_read(seq, cigar)) == 6


def test_two_base_deletion():
    seq = LEFT + "AAA" + RIGHT
    assert orl(make_read(seq, "21M2D22M")) == 3


def test_read_not_covering_flanks_is_skipped():
    seq = REF[19:]
    assert orl(make_read(seq, f"{len(seq)}M", start=19)) is None


def test_read_ending_inside_right_flank_is_skipped():
    seq = REF[:26]
    assert orl(make_read(seq, "26M")) is None


def test_substitution_inside_run_is_not_a_length():
    seq = LEFT + "AACAA" + RIGHT
    assert orl(make_read(seq, f"{len(seq)}M")) is None


def test_deleted_neighbour_base_is_skipped():
    seq = LEFT + "AAAAA" + RIGHT[1:]
    assert orl(make_read(seq, "25M1D19M")) is None


def write_bam(path, reads):
    hdr = pysam.AlignmentHeader.from_dict(HEADER)
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=hdr) as out:
        for r in reads:
            out.write(r)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))


def test_count_sample_histogram_and_filters(tmp_path):
    bam = tmp_path / "tumor" / "S1.bam"
    bam.parent.mkdir()
    full = f"{len(REF)}M"
    reads = [
        make_read(REF, full, name="ref1"),
        make_read(REF, full, name="ref2"),
        make_read(LEFT + "AAAA" + RIGHT, "20M1D24M", name="del"),
        make_read(LEFT + "AAAAAA" + RIGHT, "20M1I25M", name="ins"),
        make_read(REF, full, name="lowmapq", mapq=5),
        make_read(REF, full, name="secondary", flag=256),
        make_read(REF[19:], f"{len(REF) - 19}M", start=19, name="short"),
    ]
    write_bam(bam, reads)
    hps = pd.DataFrame([{"hp_id": "chrT:20-25:A", "chrom": "chrT", "start": 20, "end": 25,
                         "base": "A", "length": 5}])

    df = count_sample(bam, hps, Thresholds(min_mapq=20, flank=3))

    assert list(df.columns) == schemas.COLUMNS[schemas.PER_SAMPLE_COUNTS]
    got = df.sort_values("observed_length")[["observed_length", "delta", "reads", "depth"]]
    assert got.values.tolist() == [[4, -1, 1, 4], [5, 0, 2, 4], [6, 1, 1, 4]]
    assert set(df["sample"]) == {"S1"} and set(df["cohort"]) == {"tumor"}
    assert df["fraction"].sum() == pytest.approx(1.0)


def test_count_sample_site_without_reads_gives_no_rows(tmp_path):
    bam = tmp_path / "S2.bam"
    write_bam(bam, [make_read(REF[:15], "15M", name="far")])
    hps = pd.DataFrame([{"hp_id": "chrT:20-25:A", "chrom": "chrT", "start": 20, "end": 25,
                         "base": "A", "length": 5}])
    assert count_sample(bam, hps, Thresholds()).empty
