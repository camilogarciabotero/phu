from __future__ import annotations

from pathlib import Path
import random

import pyhmmer
import pytest

from phu.avger import annotation as ann
from phu.db.kofam import KOFamMetadata


class FakeAlignment:
    def __init__(self, hmm_from=1, hmm_to=10, target_from=2, target_to=20):
        self.hmm_from = hmm_from
        self.hmm_to = hmm_to
        self.target_from = target_from
        self.target_to = target_to


class FakeDomain:
    def __init__(self, score: float, included: bool = True, alignment: FakeAlignment | None = None):
        self.score = score
        self.included = included
        self.alignment = alignment or FakeAlignment()


class FakeHit:
    def __init__(
        self,
        name: str,
        score: float,
        evalue: float,
        domains: list[FakeDomain],
        length: int = 20,
    ):
        self.name = name.encode()
        self.score = score
        self.evalue = evalue
        self.domains = domains
        # Protein length: the default alignment (target 2-20) covers 95% of it.
        self.length = length


class FakeCutoffs:
    def __init__(self, available: bool, ga1=0.0, ga2=0.0):
        self._available = available
        self.gathering1 = ga1
        self.gathering2 = ga2

    def gathering_available(self):
        return self._available


class FakeHMM:
    def __init__(self, name: str, accession: str, cutoffs: FakeCutoffs | None = None, description: str | None = None):
        self.name = name.encode()
        self.accession = accession.encode()
        self.cutoffs = cutoffs
        self.description = None if description is None else description.encode()
        # Model length: the default alignment (hmm 1-10) covers all of it.
        self.M = 10


class FakeTopHits:
    def __init__(self, query: FakeHMM, hits: list[FakeHit]):
        self.query = query
        self._hits = hits

    def __iter__(self):
        return iter(self._hits)


@pytest.mark.parametrize(
    ("database", "score_type", "score", "domain_score", "evalue", "expected"),
    [
        ("pfam", "", 50.0, 20.0, 1e-20, True),
        ("pfam", "", 49.9, 20.0, 1e-20, False),
        ("pfam", "", 50.0, 19.9, 1e-20, False),
        ("kofam", "domain", 60.0, 50.0, 1e-20, True),
        ("kofam", "domain", 60.0, 49.9, 1e-20, False),
        ("kofam", "full", 50.0, 49.0, 1e-20, True),
        ("kofam", "full", 49.9, 60.0, 1e-20, False),
        ("kofam", "full", 60.0, 60.0, 1e-4, False),
    ],
)
def test_half_threshold_boundary(
    monkeypatch, database, score_type, score, domain_score, evalue, expected
):
    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    hmm = (
        FakeHMM("PF", "PF00001.1", FakeCutoffs(True, 100.0, 40.0))
        if database == "pfam"
        else FakeHMM("K00001", "K00001")
    )
    _patch_hmmsearch(
        monkeypatch,
        [FakeTopHits(hmm, [FakeHit("c|gene1", score, evalue, [FakeDomain(domain_score)])])],
    )
    results = ann._search_tracks(
        database=database,
        hmm_path=Path("hmm"),
        proteins_path=Path("proteins"),
        cfgs=[
            ann.AnnotationConfig(track="relaxed", pfam_require_ga=False, kofam_require_thresholds=False),
            ann.AnnotationConfig(track="strict", score_threshold_fraction=0.5),
        ],
        kofam_meta_by_model={"K00001": KOFamMetadata("K00001", 100.0, score_type, "all", "")},
    )
    assert results[0][1] == int(evalue <= 1e-5)
    assert results[1][1] == int(expected)
    if expected:
        assert results[1][0]["c|gene1"].threshold_value == 50.0


def _patch_hmmsearch(monkeypatch, outputs):
    def fake_hmmsearch(*args, **kwargs):
        return iter(outputs)

    monkeypatch.setattr(ann.pyhmmer, "hmmsearch", fake_hmmsearch)


def _patch_hmmfile(monkeypatch):
    class FakeHMMFile:
        def __init__(self, path):
            self.path = path

        def __enter__(self):
            return self

        def __exit__(self, exc_type, exc, tb):
            return False

    monkeypatch.setattr(ann.pyhmmer.plan7, "HMMFile", FakeHMMFile)


def _patch_sequencefile(monkeypatch):
    class FakeSequenceFile:
        def __init__(self, path, digital=True):
            self.path = path
            self.digital = digital

        def __enter__(self):
            return self

        def __exit__(self, exc_type, exc, tb):
            return False

        def read_block(self, sequences=None):
            if getattr(self, "_read", False):
                return []
            self._read = True
            return [object()]

    monkeypatch.setattr(ann.pyhmmer.easel, "SequenceFile", FakeSequenceFile)


def test_parse_contig_id_from_protein_id_pipe_and_gene_suffix():
    assert ann.parse_contig_id_from_protein_id("NODE_1|len100|gene3") == "NODE_1|len100"
    assert ann.parse_contig_id_from_protein_id("NODE_1|len100|protA") == "NODE_1|len100"
    assert ann.parse_contig_id_from_protein_id("contig42") == "contig42"


@pytest.mark.parametrize(
    ("domain_evalue", "model_span", "model_length", "min_coverage", "expected"),
    [(1e-16, 4, 10, 0.0, True), (1e-15, 4, 10, 0.0, False),
     (1e-16, 7, 20, 0.0, False), (1e-16, 4, 10, 0.5, False),
     (1e-16, 5, 10, 0.5, True)],
)
def test_dbcan_strict_thresholds(
    monkeypatch, domain_evalue, model_span, model_length, min_coverage, expected
):
    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    domain = FakeDomain(80, alignment=FakeAlignment(hmm_from=1, hmm_to=model_span))
    domain.i_evalue = domain_evalue
    model = FakeHMM("GH5_2.hmm", "")
    model.M = model_length
    _patch_hmmsearch(monkeypatch, [
        FakeTopHits(model, [
            FakeHit("ctg|gene1", 100, 1e-20, [domain])
        ])
    ])
    hits = []
    result = ann._search_tracks(
        database="dbcan", hmm_path=Path("dbcan.hmm"), proteins_path=Path("p.faa"),
        cfgs=[ann.AnnotationConfig(min_coverage=min_coverage)], dbcan_hits=hits,
    )
    assert result[0][1] == int(expected)
    assert [hit.model_id for hit in hits] == (["GH5_2"] if expected else [])
    if expected:
        assert hits[0].domain_i_evalue == domain_evalue


def test_dbcan_real_search_keeps_multiple_families_per_protein(tmp_path):
    alphabet = pyhmmer.easel.Alphabet.amino()
    rng = random.Random(12)
    sequence = "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=150))
    builder = pyhmmer.plan7.Builder(alphabet)
    background = pyhmmer.plan7.Background(alphabet)
    models = tmp_path / "profiles.hmm"
    with models.open("wb") as handle:
        for name in ("CE1.hmm", "CE4.hmm"):
            digital = pyhmmer.easel.TextSequence(name=name, sequence=sequence).digitize(alphabet)
            hmm, _, _ = builder.build(digital, background)
            hmm.write(handle)
    proteins = tmp_path / "proteins.faa"
    proteins.write_text(f">ctg|gene1\n{sequence}\n")
    hits = []
    ann._search_tracks(
        database="dbcan", hmm_path=models, proteins_path=proteins,
        cfgs=[ann.AnnotationConfig(max_evalue=10)], total_proteins=1, dbcan_hits=hits,
    )
    assert {hit.model_id for hit in hits} == {"CE1", "CE4"}
    assert all(hit.domain_i_evalue < 1e-15 for hit in hits)


def test_pfam_skips_missing_ga_by_default(monkeypatch):
    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    _patch_hmmsearch(
        monkeypatch,
        [
            FakeTopHits(
                query=FakeHMM("MISSINGGA", "PF00001.1", cutoffs=FakeCutoffs(False)),
                hits=[
                    FakeHit(
                        "ctgA|gene1",
                        score=120.0,
                        evalue=1e-20,
                        domains=[FakeDomain(80.0)],
                    )
                ],
            )
        ],
    )

    cfg = ann.AnnotationConfig(max_evalue=1e-5, pfam_require_ga=True, pfam_missing_ga_policy="skip_model")
    best, passing, models, skipped = ann._search_and_collect(
        database="pfam",
        hmm_path=Path("pfam.hmm"),
        proteins_path=Path("proteins.faa"),
        cfg=cfg,
    )

    assert models == 1
    assert skipped == 1
    assert passing == 0
    assert best == {}


def test_pfam_include_without_ga_policy(monkeypatch):
    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    _patch_hmmsearch(
        monkeypatch,
        [
            FakeTopHits(
                query=FakeHMM("NOGA", "PF00002.9", cutoffs=FakeCutoffs(False)),
                hits=[FakeHit("ctgA|gene1", score=55.0, evalue=1e-12, domains=[FakeDomain(30.0)])],
            )
        ],
    )

    cfg = ann.AnnotationConfig(
        max_evalue=1e-5,
        pfam_require_ga=True,
        pfam_missing_ga_policy="include_without_ga",
    )
    best, passing, models, skipped = ann._search_and_collect(
        database="pfam",
        hmm_path=Path("pfam.hmm"),
        proteins_path=Path("proteins.faa"),
        cfg=cfg,
    )

    assert models == 1
    assert skipped == 0
    assert passing == 1
    rec = best["ctgA|gene1"]
    assert rec.model_accession == "PF00002"
    assert rec.threshold_value is None


def test_pfam_hit_keeps_hmm_name_and_description(monkeypatch):
    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    _patch_hmmsearch(
        monkeypatch,
        [
            FakeTopHits(
                query=FakeHMM(
                    "Peptidase_S21",
                    "PF00003.1",
                    cutoffs=FakeCutoffs(True, ga1=20.0, ga2=10.0),
                    description="Peptidase family",
                ),
                hits=[FakeHit("ctgA|gene1", score=55.0, evalue=1e-12, domains=[FakeDomain(30.0)])],
            )
        ],
    )

    best, _, _, _ = ann._search_and_collect(
        database="pfam",
        hmm_path=Path("pfam.hmm"),
        proteins_path=Path("proteins.faa"),
        cfg=ann.AnnotationConfig(max_evalue=1e-5),
    )

    rec = best["ctgA|gene1"]
    assert rec.model_name == "Peptidase_S21"
    assert rec.model_description == "Peptidase family"


def test_pfam_best_hit_is_highest_effective_score_then_evalue_then_accession(monkeypatch):
    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    _patch_hmmsearch(
        monkeypatch,
        [
            FakeTopHits(
                query=FakeHMM("A", "PF00010.1", cutoffs=FakeCutoffs(True, ga1=20.0, ga2=10.0)),
                hits=[FakeHit("ctgA|gene1", score=40.0, evalue=1e-8, domains=[FakeDomain(15.0)])],
            ),
            FakeTopHits(
                query=FakeHMM("B", "PF00009.1", cutoffs=FakeCutoffs(True, ga1=20.0, ga2=10.0)),
                hits=[FakeHit("ctgA|gene1", score=40.0, evalue=1e-8, domains=[FakeDomain(12.0)])],
            ),
        ],
    )

    cfg = ann.AnnotationConfig(max_evalue=1e-5)
    best, passing, _, _ = ann._search_and_collect(
        database="pfam",
        hmm_path=Path("pfam.hmm"),
        proteins_path=Path("proteins.faa"),
        cfg=cfg,
    )

    assert passing == 2
    assert best["ctgA|gene1"].model_accession == "PF00009"


def test_kofam_domain_vs_full_threshold_logic(monkeypatch):
    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    _patch_hmmsearch(
        monkeypatch,
        [
            FakeTopHits(
                query=FakeHMM("K00001", "K00001"),
                hits=[FakeHit("ctgA|gene1", score=40.0, evalue=1e-30, domains=[FakeDomain(80.0)])],
            ),
            FakeTopHits(
                query=FakeHMM("K00002", "K00002"),
                hits=[FakeHit("ctgA|gene2", score=70.0, evalue=1e-30, domains=[FakeDomain(45.0)])],
            ),
        ],
    )

    cfg = ann.AnnotationConfig(max_evalue=1e-5)
    kofam_meta = {
        "K00001": KOFamMetadata(
            ko_id="K00001",
            threshold=50.0,
            score_type="domain",
            profile_type="all families",
            definition="a",
        ),
        "K00002": KOFamMetadata(
            ko_id="K00002",
            threshold=60.0,
            score_type="full",
            profile_type="all families",
            definition="b",
        ),
    }

    best, passing, models, skipped = ann._search_and_collect(
        database="kofam",
        hmm_path=Path("kofam.hmm"),
        proteins_path=Path("proteins.faa"),
        cfg=cfg,
        kofam_meta_by_model=kofam_meta,
    )

    assert models == 2
    assert skipped == 0
    assert passing == 2
    assert best["ctgA|gene1"].effective_score == pytest.approx(80.0)
    assert best["ctgA|gene1"].score_type == "domain"
    assert best["ctgA|gene2"].effective_score == pytest.approx(70.0)
    assert best["ctgA|gene2"].score_type == "full"


def test_kofam_rejects_evalue_above_limit(monkeypatch):
    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    _patch_hmmsearch(
        monkeypatch,
        [
            FakeTopHits(
                query=FakeHMM("K00003", "K00003"),
                hits=[FakeHit("ctgA|gene1", score=999.0, evalue=1e-2, domains=[FakeDomain(999.0)])],
            )
        ],
    )

    cfg = ann.AnnotationConfig(max_evalue=1e-5)
    kofam_meta = {
        "K00003": KOFamMetadata(
            ko_id="K00003",
            threshold=1.0,
            score_type="full",
            profile_type="all families",
            definition="c",
        )
    }

    best, passing, _, _ = ann._search_and_collect(
        database="kofam",
        hmm_path=Path("kofam.hmm"),
        proteins_path=Path("proteins.faa"),
        cfg=cfg,
        kofam_meta_by_model=kofam_meta,
    )

    assert passing == 0
    assert best == {}


def test_all_hits_output_written_with_header(tmp_path, monkeypatch):
    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    _patch_hmmsearch(
        monkeypatch,
        [
            FakeTopHits(
                query=FakeHMM("A", "PF00021.1", cutoffs=FakeCutoffs(True, ga1=20.0, ga2=10.0)),
                hits=[FakeHit("ctgA|gene1", score=30.0, evalue=1e-9, domains=[FakeDomain(12.0)])],
            )
        ],
    )

    out = tmp_path / "all_hits.tsv"
    cfg = ann.AnnotationConfig(max_evalue=1e-5, keep_all_hits=True, all_hits_path=out)
    with pytest.raises(ValueError):
        ann.annotate_proteins_complete_databases(tmp_path / "proteins.faa", ann.AnnotationConfig(keep_all_hits=True))

    handle, writer = ann._open_all_hits_writer(out)
    try:
        best, passing, _, _ = ann._search_and_collect(
            database="pfam",
            hmm_path=Path("pfam.hmm"),
            proteins_path=Path("proteins.faa"),
            cfg=cfg,
            all_hits_writer=writer,
        )
    finally:
        handle.close()

    text = out.read_text()
    lines = [line for line in text.splitlines() if line.strip()]
    assert lines[0].startswith("protein_id\tcontig_id\tdatabase")
    assert "ctgA|gene1" in lines[1]
    assert passing == 1
    assert "ctgA|gene1" in best

class _Rows:
    def __init__(self):
        self.rows = []

    def writerow(self, row):
        self.rows.append(row)


def _track_configs():
    relaxed = ann.AnnotationConfig(
        pfam_require_ga=False, kofam_require_thresholds=False, track="relaxed"
    )
    return [relaxed, ann.AnnotationConfig(track="strict")]


def _pfam_outputs():
    return [
        FakeTopHits(
            query=FakeHMM("famA", "PF00001.1", cutoffs=FakeCutoffs(True, 50.0, 40.0)),
            hits=[
                FakeHit("ctgA|gene1", score=80.0, evalue=1e-30, domains=[FakeDomain(70.0)]),
                # Below the sequence GA: relaxed only.
                FakeHit("ctgA|gene2", score=45.0, evalue=1e-12, domains=[FakeDomain(44.0)]),
                # Above the sequence GA, below the domain GA: relaxed only.
                FakeHit("ctgA|gene3", score=60.0, evalue=1e-15, domains=[FakeDomain(30.0)]),
                # Above the E-value limit: neither track.
                FakeHit("ctgA|gene4", score=90.0, evalue=1e-2, domains=[FakeDomain(90.0)]),
            ],
        ),
        FakeTopHits(
            # No GA cutoffs: the strict track skips the model.
            query=FakeHMM("famB", "PF00002.3", cutoffs=FakeCutoffs(False)),
            hits=[FakeHit("ctgA|gene1", score=95.0, evalue=1e-40, domains=[FakeDomain(95.0)])],
        ),
    ]


def _kofam_outputs():
    return [
        FakeTopHits(
            query=FakeHMM("K00001", "K00001"),
            hits=[
                FakeHit("ctgA|gene1", score=40.0, evalue=1e-30, domains=[FakeDomain(80.0)]),
                FakeHit("ctgA|gene2", score=90.0, evalue=1e-30, domains=[FakeDomain(20.0)]),
            ],
        ),
        FakeTopHits(
            # No threshold in ko_list: relaxed only.
            query=FakeHMM("K00002", "K00002"),
            hits=[FakeHit("ctgA|gene3", score=70.0, evalue=1e-30, domains=[FakeDomain(45.0)])],
        ),
    ]


_KOFAM_META = {
    "K00001": KOFamMetadata(
        ko_id="K00001", threshold=50.0, score_type="domain",
        profile_type="all families", definition="a",
    ),
    "K00002": KOFamMetadata(
        ko_id="K00002", threshold=None, score_type="full",
        profile_type="all families", definition="b",
    ),
}


@pytest.mark.parametrize(
    "database, outputs, meta",
    [("pfam", _pfam_outputs, None), ("kofam", _kofam_outputs, _KOFAM_META)],
)
def test_one_search_gives_each_track_what_its_own_search_gave(
    monkeypatch, database, outputs, meta
):
    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    searches = []

    def fake_hmmsearch(*args, **kwargs):
        searches.append(1)
        return iter(outputs())

    monkeypatch.setattr(ann.pyhmmer, "hmmsearch", fake_hmmsearch)
    common = dict(
        database=database,
        hmm_path=Path("db.hmm"),
        proteins_path=Path("proteins.faa"),
        kofam_meta_by_model=meta,
    )
    cfgs = _track_configs()

    separate, separate_rows = [], []
    for cfg in cfgs:
        rows = _Rows()
        separate.append(ann._search_and_collect(cfg=cfg, all_hits_writer=rows, **common))
        separate_rows.append(rows.rows)
    assert len(searches) == 2

    searches.clear()
    writers = [_Rows(), _Rows()]
    together = ann._search_tracks(cfgs=cfgs, all_hits_writers=writers, **common)

    assert len(searches) == 1
    assert together == separate
    assert [writer.rows for writer in writers] == separate_rows
    relaxed, strict = together
    # The strict track is a strict subset here, and each hit carries its track.
    assert set(strict[0]) < set(relaxed[0])
    assert {hit.track for hit in relaxed[0].values()} == {"relaxed"}
    assert {hit.track for hit in strict[0].values()} == {"strict"}


def test_tracks_searched_together_must_share_search_settings():
    cfgs = [ann.AnnotationConfig(threads=1), ann.AnnotationConfig(threads=2)]
    with pytest.raises(ValueError, match="share threads"):
        ann._search_tracks(
            database="pfam", hmm_path=Path("db.hmm"), proteins_path=Path("p.faa"), cfgs=cfgs
        )


class FakePhrogHMM:
    def __init__(self, name: str, length: int):
        self.name = name.encode()
        self.accession = None
        self.description = None
        self.M = length


def _phrog_search(monkeypatch, hits, **strict):
    from phu.db.phrog import PhrogAnnotation

    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    _patch_hmmsearch(monkeypatch, [FakeTopHits(FakePhrogHMM("phrog_7", 100), hits)])
    return ann._search_tracks(
        database="phrog",
        hmm_path=Path("phrog.hmm"),
        proteins_path=Path("proteins.faa"),
        cfgs=[
            ann.AnnotationConfig(phrog_require_thresholds=False, track="relaxed"),
            ann.AnnotationConfig(track="strict", **strict),
        ],
        phrog_annotations={"phrog_7": PhrogAnnotation("phrog_7", "anti-restriction", "moron")},
    )


def _phrog_hit(name, score, *pieces, evalue=1e-20, length=100):
    """A hit whose domains align (hmm_from, hmm_to, target_from, target_to)."""
    hit = FakeHit(
        name,
        score=score,
        evalue=evalue,
        domains=[FakeDomain(score, alignment=FakeAlignment(*piece)) for piece in pieces],
    )
    hit.length = length
    return hit


def test_phrog_strict_track_needs_bit_score_and_both_coverages(monkeypatch):
    relaxed, strict = _phrog_search(
        monkeypatch,
        [
            _phrog_hit("c|gene1", 60.0, (1, 40, 1, 40)),  # exactly at every limit
            _phrog_hit("c|gene2", 59.9, (1, 100, 1, 100)),  # score too low
            _phrog_hit("c|gene3", 300.0, (1, 39, 1, 100)),  # 39% of the model
            _phrog_hit("c|gene4", 300.0, (1, 100, 1, 39)),  # 39% of the protein
            _phrog_hit("c|gene5", 300.0, (1, 100, 1, 100), evalue=1e-3),  # fails the E-value
            # Two domains: 25% + 25% of the model, overlapping pieces of the protein.
            _phrog_hit("c|gene6", 300.0, (1, 25, 1, 30), (61, 85, 21, 50)),
        ],
    )

    assert set(relaxed[0]) == {"c|gene1", "c|gene2", "c|gene3", "c|gene4", "c|gene6"}
    assert set(strict[0]) == {"c|gene1", "c|gene6"}
    hit = strict[0]["c|gene1"]
    assert (hit.database, hit.model_id, hit.model_description) == (
        "phrog",
        "phrog_7",
        "anti-restriction",
    )
    assert (hit.model_coverage, hit.protein_coverage) == (pytest.approx(0.4), pytest.approx(0.4))
    assert (hit.threshold_source, hit.threshold_value) == ("phrog_score_coverage", 60.0)
    assert relaxed[0]["c|gene1"].threshold_value is None
    split = strict[0]["c|gene6"]
    assert (split.model_coverage, split.protein_coverage) == (pytest.approx(0.5), pytest.approx(0.5))


def test_phrog_thresholds_are_configurable(monkeypatch):
    _, strict = _phrog_search(
        monkeypatch,
        [_phrog_hit("c|gene1", 30.0, (1, 20, 1, 20))],
        phrog_min_score=25.0,
        min_coverage=0.2,
    )

    assert set(strict[0]) == {"c|gene1"}


def test_kofam_half_threshold_and_coverage_boundary(monkeypatch):
    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    model = FakeHMM("K01916", "K01916")
    model.M = 100
    hits = [
        _phrog_hit("c|gene1", 160, (1, 41, 1, 95)),
        _phrog_hit("c|gene2", 160, (1, 40, 1, 40)),
        _phrog_hit("c|gene3", 160, (1, 39, 1, 95)),
        _phrog_hit("c|gene4", 160, (1, 41, 1, 39)),
    ]
    _patch_hmmsearch(monkeypatch, [FakeTopHits(model, hits)])
    relaxed, strict, previous = ann._search_tracks(
        database="kofam",
        hmm_path=Path("k.hmm"),
        proteins_path=Path("p.faa"),
        cfgs=[
            ann.AnnotationConfig(kofam_require_thresholds=False, track="relaxed"),
            ann.AnnotationConfig(score_threshold_fraction=0.5),
            ann.AnnotationConfig(score_threshold_fraction=0.5, min_coverage=0.5),
        ],
        kofam_meta_by_model={
            "K01916": KOFamMetadata("K01916", 287.97, "domain", "all", "")
        },
    )
    assert set(relaxed[0]) == {"c|gene1", "c|gene2", "c|gene3", "c|gene4"}
    assert set(strict[0]) == {"c|gene1", "c|gene2"}
    assert not previous[0]


def test_coverage_rule_gates_strict_pfam_and_kofam_but_not_relaxed(monkeypatch):
    _patch_hmmfile(monkeypatch)
    _patch_sequencefile(monkeypatch)
    # GA passes, but the alignment covers only 19 of 100 protein residues.
    _patch_hmmsearch(
        monkeypatch,
        [
            FakeTopHits(
                query=FakeHMM("DOM", "PF00001.1", cutoffs=FakeCutoffs(True, 10.0, 10.0)),
                hits=[FakeHit("c|gene1", score=120.0, evalue=1e-20, domains=[FakeDomain(80.0)], length=100)],
            )
        ],
    )
    cfgs = [
        ann.AnnotationConfig(pfam_require_ga=False, track="relaxed"),
        ann.AnnotationConfig(track="strict"),
        ann.AnnotationConfig(track="strict", min_coverage=0.1),
    ]

    pfam = ann._search_tracks(
        database="pfam", hmm_path=Path("p.hmm"), proteins_path=Path("p.faa"), cfgs=cfgs
    )
    assert [set(result[0]) for result in pfam] == [{"c|gene1"}, set(), {"c|gene1"}]
    assert pfam[0][0]["c|gene1"].protein_coverage == pytest.approx(0.19)

    _patch_hmmsearch(
        monkeypatch,
        [
            FakeTopHits(
                query=FakeHMM("K00001", "K00001"),
                hits=[FakeHit("c|gene1", score=120.0, evalue=1e-20, domains=[FakeDomain(80.0)], length=100)],
            )
        ],
    )
    from phu.db.kofam import KOFamMetadata

    kofam = ann._search_tracks(
        database="kofam",
        hmm_path=Path("k.hmm"),
        proteins_path=Path("p.faa"),
        cfgs=[
            ann.AnnotationConfig(kofam_require_thresholds=False, track="relaxed"),
            ann.AnnotationConfig(track="strict"),
        ],
        kofam_meta_by_model={"K00001": KOFamMetadata("K00001", 50.0, "full", "trim", "d")},
    )
    assert [set(result[0]) for result in kofam] == [{"c|gene1"}, set()]
