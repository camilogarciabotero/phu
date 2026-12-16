from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from phu.avger.annotation import (
    AnnotationConfig,
    AnnotationResults,
    annotate_proteins_tracks,
)


@dataclass(frozen=True)
class AvgAnnotationResults:
    """Independent relaxed scoring and strict functional annotation tracks."""

    relaxed: AnnotationResults
    strict: AnnotationResults


def annotate_avg_tracks(
    proteins_faa: Path,
    *,
    threads: int = 1,
    scoring_evalue: float = 1e-5,
    keep_all_hits: bool = False,
    relaxed_all_hits_path: Path | None = None,
    strict_all_hits_path: Path | None = None,
    phrog: bool = True,
    min_coverage: float = 0.4,
) -> AvgAnnotationResults:
    """Annotate Pfam, KOfam, dbCAN and (unless ``phrog`` is false) PHROG.

    The relaxed track uses only the independent E-value cutoff. The strict
    track uses half Pfam GA and KOfam adaptive thresholds, a PHROG bit score of
    at least 60, and in every database an alignment over at least
    ``min_coverage`` of both the model and the protein, for functional calls.
    """
    if keep_all_hits and (
        relaxed_all_hits_path is None or strict_all_hits_path is None
    ):
        raise ValueError(
            "both all-hit paths are required when keep_all_hits is True"
        )

    # One search of each database serves both tracks: they differ only in the
    # thresholds applied to the hits.
    relaxed, strict = annotate_proteins_tracks(
        proteins_faa,
        [
            AnnotationConfig(
                threads=threads,
                max_evalue=scoring_evalue,
                keep_all_hits=keep_all_hits,
                all_hits_path=relaxed_all_hits_path,
                pfam_require_ga=False,
                kofam_require_thresholds=False,
                phrog_require_thresholds=False,
                min_coverage=min_coverage,
                track="relaxed",
            ),
            AnnotationConfig(
                threads=threads,
                max_evalue=scoring_evalue,
                keep_all_hits=keep_all_hits,
                all_hits_path=strict_all_hits_path,
                score_threshold_fraction=0.5,
                min_coverage=min_coverage,
                track="strict",
            ),
        ],
        phrog=phrog,
        dbcan=True,
    )
    return AvgAnnotationResults(relaxed=relaxed, strict=strict)
