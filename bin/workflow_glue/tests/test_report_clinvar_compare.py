"""Test the ClinVar comparison report."""
import gzip

import pytest
from workflow_glue import report_clinvar_compare as rcc


@pytest.mark.parametrize("clnsig,expected", [
    ("Pathogenic", "Pathogenic"),
    ("Pathogenic/Likely_pathogenic", "Pathogenic"),
    ("Likely_pathogenic", "Likely pathogenic"),
    # the value is cleaned (underscores -> spaces) before classification in the parser
    ("Likely pathogenic", "Likely pathogenic"),
    ("Uncertain_significance", "Uncertain significance"),
    ("Uncertain significance", "Uncertain significance"),
    ("Conflicting_interpretations_of_pathogenicity", "Conflicting"),
    ("Benign", "Benign"),
    ("Benign/Likely_benign", "Benign"),
    ("Likely_benign", "Likely benign"),
    ("risk_factor", "Other"),
    ("", "Other"),
    (None, "Other"),
])
def test_classify(clnsig, expected):
    """Check CLNSIG strings map to the right class."""
    assert rcc.classify(clnsig) == expected


@pytest.mark.parametrize("gt,expected", [
    ("0/1", "het"), ("1|0", "het"), ("1/2", "het"), ("1/1", "hom"),
    ("1", "hemi"), ("0/0", "ref"), ("./.", "missing"), ("", "missing"),
])
def test_zygosity(gt, expected):
    """Check genotype classification."""
    assert rcc.zygosity(gt) == expected


def _write_vcf(path, records):
    header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    body = "".join(records).encode()
    # two gzip members, like bgzip output
    data = header.encode() + body
    half = len(data) // 2
    path.write_bytes(gzip.compress(data[:half]) + gzip.compress(data[half:]))


def _record(chrom, pos, sig, gt="0/1"):
    ann = "G|missense_variant|MODERATE|BRCA1|ENSG|transcript|ENST|coding|1/2|c.1A>G|p.Met1Val|"
    info = f"CLNSIG={sig};CLNDN=Some_condition|Other_one;CLNREVSTAT=criteria_provided;ANN={ann}"
    return f"{chrom}\t{pos}\t.\tA\tG\t30\tPASS\t{info}\tGT:DP\t{gt}:20\n"


def test_parse_and_compare(tmp_path):
    """Parse VCFs laid out as <outdir>/<sample>/02_snp/ and build the comparison."""
    for sample, recs in {
        "s1": [_record("chr1", 100, "Likely_pathogenic"), _record("chr2", 5, "Benign", "1/1")],
        "s2": [_record("chr1", 100, "Likely_pathogenic", "1/1")],
    }.items():
        folder = tmp_path / sample / "02_snp"
        folder.mkdir(parents=True)
        _write_vcf(folder / f"{sample}{rcc.VCF_SUFFIX}", recs)
    # hidden folders (e.g. launcher run directories) are ignored
    (tmp_path / ".runs" / "x" / "02_snp").mkdir(parents=True)
    (tmp_path / ".runs" / "x" / "02_snp" / f"x{rcc.VCF_SUFFIX}").write_bytes(b"")

    found = rcc.discover(str(tmp_path))
    assert sorted(found) == ["s1", "s2"]

    parsed = {s: rcc.parse_clinvar_vcf(p) for s, p in found.items()}
    variant = parsed["s1"][("chr1", 100, "A", "G")]
    assert variant["cls"] == "Likely pathogenic"
    assert variant["gene"] == "BRCA1"
    assert variant["cond"] == "Some condition; Other one"
    assert variant["hgvs_p"] == "p.Met1Val"

    data = rcc.build_data(parsed)
    assert data["samples"] == ["s1", "s2"]
    # most severe first; the shared variant has a genotype in both samples
    assert data["variants"][0][8] == "Likely pathogenic"
    assert [g[1] for g in data["variants"][0][12]] == ["het", "hom"]
    assert data["variants"][1][12][1] is None  # benign variant only in s1

    stats = rcc.summarise(parsed)
    assert stats["per_sample"]["s1"]["classes"]["Likely pathogenic"] == 1
    assert stats["relevant_in_all"] == 1
    assert stats["matrix_relevant"][("s1", "s2")] == (1, 100.0)


def test_empty_vcf_is_tolerated(tmp_path):
    """A ClinVar file without records (unsupported genome build) gives no variants."""
    path = tmp_path / "empty.vcf.gz"
    path.write_bytes(gzip.compress(b""))
    assert rcc.parse_clinvar_vcf(str(path)) == {}


def test_html_escapes_untrusted_text(tmp_path):
    """Text from the VCF must never reach the page as markup."""
    evil = "<script>alert(1)</script>"
    folder = tmp_path / "s1" / "02_snp"
    folder.mkdir(parents=True)
    _write_vcf(folder / f"s1{rcc.VCF_SUFFIX}", [_record("chr1", 1, "Pathogenic").replace("Some_condition", evil)])
    parsed = {"s1": rcc.parse_clinvar_vcf(str(folder / f"s1{rcc.VCF_SUFFIX}"))}
    page = rcc.render_html(
        rcc.build_data(parsed), rcc.summarise(parsed), {"s1": "x"}, "t")
    assert evil not in page
