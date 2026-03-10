from pathlib import Path

from haplo_analyzer import HaplogroupEngine, HaploMarker, ProgressStore, VCFAnalyzer


def test_build_detection_from_header(tmp_path: Path):
    vcf = tmp_path / "sample.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh37\n"
        "##contig=<ID=1,length=249250621>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        encoding="utf-8",
    )
    build, reason = VCFAnalyzer(vcf, logger=lambda _: None).detect_build()
    assert build == "hg19"
    assert "header" in reason


def test_dot_alt_means_ref(tmp_path: Path):
    vcf = tmp_path / "sample.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "Y\t100\t.\tA\t.\t.\t.\t.\n"
        "MT\t200\t.\tC\tT\t.\t.\t.\n",
        encoding="utf-8",
    )

    y, mt = VCFAnalyzer(vcf, logger=lambda _: None).parse_variants(lambda _: None)
    assert y[0].alt == "A"
    assert mt[0].alt == "T"


def test_terminal_haplogroup_selection():
    vars_ = [
        type("V", (), {"pos": 100, "ref": "A", "alt": "G"})(),
        type("V", (), {"pos": 300, "ref": "C", "alt": "T"})(),
    ]
    markers = [
        HaploMarker(haplogroup="R", position=100, ref="A", alt="G", parent="ROOT"),
        HaploMarker(haplogroup="R1b", position=300, ref="C", alt="T", parent="R"),
    ]
    result = HaplogroupEngine.terminal_haplogroup(vars_, markers)
    assert result["haplogroup"] == "R1b"


def test_progress_store_roundtrip(tmp_path: Path):
    store = ProgressStore(tmp_path / "cp.json")
    payload = {"hello": "world"}
    store.save(payload)
    assert store.load() == payload
