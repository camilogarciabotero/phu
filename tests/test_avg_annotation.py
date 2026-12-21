import csv
import io
from pathlib import Path

import pytest

from phu.avger.tracks import annotate_avg_tracks
from phu.avger.annotation import AnnotationConfig, AnnotationHit, AnnotationResults, _write_hit


def empty_results():
    return AnnotationResults({}, {}, 0, 0, 0)


def test_annotation_config_validates_track():
    assert AnnotationConfig(track="relaxed").track == "relaxed"
    assert AnnotationConfig(kofam_require_thresholds=False).kofam_require_thresholds is False
    with pytest.raises(ValueError, match="track"):
        AnnotationConfig(track="other")


def test_avg_annotation_searches_once_for_both_tracks(monkeypatch, tmp_path: Path):
    calls = []

    def fake_annotate(proteins_path, configs, *, phrog, dbcan):
        assert phrog is True
        assert dbcan is True
        calls.append((proteins_path, list(configs)))
        return [empty_results() for _ in configs]

    monkeypatch.setattr("phu.avger.tracks.annotate_proteins_tracks", fake_annotate)

    result = annotate_avg_tracks(tmp_path / "proteins.faa", threads=4)

    assert result.relaxed.passing_hit_count == 0
    assert len(calls) == 1
    relaxed, strict = calls[0][1]
    assert relaxed.track == "relaxed"
    assert relaxed.pfam_require_ga is False
    assert relaxed.kofam_require_thresholds is False
    assert strict.track == "strict"
    assert strict.pfam_require_ga is True
    assert strict.kofam_require_thresholds is True
    assert strict.min_coverage == 0.4
    assert relaxed.threads == strict.threads == 4


def test_avg_annotation_requires_both_raw_hit_paths():
    with pytest.raises(ValueError, match="both all-hit paths"):
        annotate_avg_tracks(
            Path("proteins.faa"),
            keep_all_hits=True,
            relaxed_all_hits_path=Path("relaxed.tsv"),
        )


@pytest.mark.parametrize(
    ("threshold", "expected"),
    [(1e-15, "1e-15"), (42.5, "42.5"), (None, "")],
)
def test_hit_threshold_serialization_preserves_small_values(threshold, expected):
    hit = AnnotationHit(
        protein_id="p", contig_id="c", database="dbcan", model_id="m",
        model_accession="m", score_type="full", effective_score=50, full_score=50,
        domain_score=None, evalue=1e-20, hmm_from=None, hmm_to=None,
        target_from=None, target_to=None, threshold_source="dbcan_domain_evalue_coverage",
        threshold_value=threshold,
    )
    output = io.StringIO()
    _write_hit(csv.writer(output), hit)

    assert next(csv.reader(io.StringIO(output.getvalue())))[-1] == expected
