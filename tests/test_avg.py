import json
import csv
from pathlib import Path

import pytest

import phu.commands.avger as avg
from phu.avger.tracks import AvgAnnotationResults
from phu.avger.reference import AvgReference
from phu.avger.annotation import AnnotationHit, AnnotationResults
from phu.core.gene_prediction import CacheArtifact, PredictedGene


def _mock_avg_outputs(config, *args, **kwargs):
    manifest = config.output_folder / ".phu" / "run.json"
    manifest.parent.mkdir()
    manifest.write_text("{}")
    return ()


def test_avg_config_defaults_and_validation(tmp_path: Path):
    input_contigs = tmp_path / "contigs.fna"
    input_contigs.write_text(">contig-1\nATG\n")
    config = avg.AvgConfig(input_contigs=input_contigs)

    assert config.output_folder == Path("phu-avger")
    assert config.mode == "meta"
    assert config.translation_table is None
    assert config.min_amg_weight == 0.6
    assert config.filter_mode == "standard"
    assert config.scoring_evalue == 1e-5
    assert config.min_coverage == 0.4

    with pytest.raises(ValueError, match="min_amg_weight"):
        avg.AvgConfig(input_contigs=config.input_contigs, min_amg_weight=1.1)
    with pytest.raises(ValueError, match="filter_mode"):
        avg.AvgConfig(input_contigs=config.input_contigs, filter_mode="bad")
    with pytest.raises(TypeError, match="context"):
        avg.AvgConfig(input_contigs=config.input_contigs, context=False)


def test_require_databases_resolves_every_database_avger_uses(monkeypatch):
    resolved = []
    monkeypatch.setattr(avg, "resolve_db", resolved.append)

    avg.require_databases()
    avg.require_databases(phrog=False)

    assert resolved == ["pfam", "kofam", "avg", "dbcan", "phrog", "pfam", "kofam", "avg", "dbcan"]


def test_run_avg_reuses_prediction_cache_and_passes_track_paths(monkeypatch, tmp_path):
    input_contigs = tmp_path / "contigs.fna"
    input_contigs.write_text(">contig-1\nATG\n")
    prediction = CacheArtifact(
        proteins_path=tmp_path / "proteins.faa",
        protein_count=1,
        cache_hit=True,
        cache_key="cache-key",
    )
    calls = {}
    monkeypatch.setattr(avg, "require_databases", lambda phrog: None)
    monkeypatch.setattr(avg, "has_binary_models", lambda name: True)
    monkeypatch.setattr(avg, "get_or_predict_proteins", lambda *args, **kwargs: prediction)
    monkeypatch.setattr(avg, "_write_avg_outputs", _mock_avg_outputs)
    monkeypatch.setattr(
        avg,
        "annotate_avg_tracks",
        lambda *args, **kwargs: calls.update(kwargs) or AvgAnnotationResults(
            AnnotationResults({}, {}, 0, 0, 0), AnnotationResults({}, {}, 0, 0, 0)
        ),
    )

    result = avg.run_avg(avg.AvgConfig(input_contigs=input_contigs, output_folder=tmp_path / "out", keep_hits=True))

    assert result.prediction.cache_hit is True
    assert calls["relaxed_all_hits_path"].name == "hmm-hits-relaxed.tsv.gz"
    assert calls["strict_all_hits_path"].name == "hmm-hits-strict.tsv.gz"
    assert calls["min_coverage"] == 0.4


def test_avg_outputs_preserve_pfam_and_kofam_function_metadata(monkeypatch, tmp_path):
    input_contigs = tmp_path / "contigs.fna"
    input_contigs.write_text(">contig-1\nATG\n")
    gene = PredictedGene("contig-1", "contig-1|gene1", 1, 30, 1, 1, "ATG", "M")

    def hit(database, model_id, name, description):
        return AnnotationHit(
            protein_id=gene.gene_id,
            contig_id=gene.contig_id,
            database=database,
            model_id=model_id,
            model_accession=model_id,
            score_type="full",
            effective_score=50,
            full_score=50,
            domain_score=None,
            evalue=1e-10,
            hmm_from=None,
            hmm_to=None,
            target_from=None,
            target_to=None,
            threshold_source="test",
            threshold_value=1,
            model_name=name,
            model_description=description,
        )

    relaxed_hit = hit("pfam", "PF00001", "PF test", "Pfam function")
    strict_hit = hit("kofam", "K00001", "K00001", "KOfam function")
    annotations = AvgAnnotationResults(
        AnnotationResults({relaxed_hit.protein_id: relaxed_hit}, {}, 1, 1, 0),
        AnnotationResults({}, {strict_hit.protein_id: strict_hit}, 1, 1, 0),
    )
    prediction = CacheArtifact(tmp_path / "proteins.faa", 1, True, "key", genes=[gene])
    provenance = {"source": "local", "bundle_version": "phu-db-test"}
    monkeypatch.setattr(avg, "resolve_db", lambda name: tmp_path / name)
    monkeypatch.setattr(avg, "bundle_provenance", lambda: provenance)
    monkeypatch.setattr(
        avg,
        "load_avg_reference",
        lambda root: AvgReference(
            scores=[{"database": "pfam", "accession": "PF00001", "v_score": "9", "vl_score": "2"}],
            positive=[],
            filters=[],
        ),
    )

    avg.write_avg_outputs(avg.AvgConfig(input_contigs=input_contigs, output_folder=tmp_path / "out"), prediction, annotations)

    header, row = (tmp_path / "out" / "detailed" / "gene-annotations.tsv").read_text().splitlines()
    assert "pfam_name" in header
    assert "pfam_description" in header
    assert "kofam_name" in header
    assert "kofam_description" in header
    assert "K00001" in row
    assert "KOfam function" in row
    evidence = (tmp_path / "out" / "detailed" / "avg-evidence.tsv").read_text()
    assert "PF test" in evidence
    assert "Pfam function" in evidence
    assert not (tmp_path / "out" / "run.json").exists()
    run = json.loads((tmp_path / "out" / ".phu" / "run.json").read_text())
    assert run["phu_db"] == provenance
    assert "avg_reference" not in run


def test_dbcan_curates_candidates_and_gcf_rescues_without_creating_scores(monkeypatch, tmp_path):
    contigs = tmp_path / "contigs.fna"
    contigs.write_text(">contig-1\nATG\n")
    genes = [
        PredictedGene("contig-1", f"contig-1|gene{n}", 1, 30, 1, n, "ATG", "M")
        for n in range(1, 5)
    ]

    def hit(gene, database, model):
        return AnnotationHit(
            protein_id=gene.gene_id, contig_id=gene.contig_id,
            database=database, model_id=model, model_accession=model,
            score_type="full", effective_score=80, full_score=80, domain_score=80,
            evalue=1e-20, hmm_from=1, hmm_to=50, target_from=1, target_to=50,
            threshold_source="test", threshold_value=1, model_coverage=0.8,
            protein_coverage=0.8, domain_i_evalue=1e-18,
        )

    relaxed = {gene.gene_id: hit(gene, "pfam", "PF00001" if n < 3 else "PF00002")
               for n, gene in enumerate(genes)}
    dbcan = [hit(genes[0], "dbcan", "CE1"), hit(genes[1], "dbcan", "CE1"),
             hit(genes[1], "dbcan", "CE4"), hit(genes[2], "dbcan", "CE1_2"),
             hit(genes[3], "dbcan", "CE1")]
    annotations = AvgAnnotationResults(
        AnnotationResults(relaxed, {}, 4, 2, 0),
        AnnotationResults({}, {}, 5, 2, 0, dbcan_hits=dbcan),
    )
    reference = AvgReference(
        scores=[
            {"database": "pfam", "accession": "PF00001", "v_score": "1", "vl_score": "1"},
            {"database": "pfam", "accession": "PF00002", "v_score": "10", "vl_score": "15"},
        ],
        positive=[{"database": "dbcan", "accession": "CE1", "proposed_class": "putative_amg",
                   "name": "esterase", "amg_weight": "1"}],
        filters=[{"database": "dbcan", "accession": "CE4", "proposed_class": "putative_amg",
                  "filter_category": "filter_essential"}],
    )
    monkeypatch.setattr(avg, "resolve_db", lambda name: tmp_path / name)
    monkeypatch.setattr(avg, "bundle_provenance", lambda: {})
    monkeypatch.setattr(avg, "load_avg_reference", lambda root: reference)
    monkeypatch.setattr(
        "phu.avger.context._run_igua",
        lambda records, workdir, threads: {
            "cluster_id": [record.name for record in records],
            "gcf_id": ["GCF1"] * len(records),
        },
    )
    out = tmp_path / "out"
    prediction = CacheArtifact(tmp_path / "proteins.faa", 4, True, "key", genes=genes)
    avg.write_avg_outputs(avg.AvgConfig(input_contigs=contigs, output_folder=out),
                          prediction, annotations)

    def read_rows(path):
        with (out / path).open() as f:
            return list(csv.DictReader(f, delimiter="\t"))

    rows = read_rows("detailed/gene-annotations.tsv")
    assert [row["rule_avg_candidate"] for row in rows] == ["true", "true", "true", "false"]
    assert (rows[0]["classification_status"], rows[0]["avg_class"]) == ("classified", "putative_amg")
    assert rows[1]["classification_status"] == "filtered"
    assert rows[2]["classification_status"] == "unclassified_candidate"
    assert rows[2]["dbcan_ids"] == "CE1_2"
    assert rows[3]["gcf_rescued"] == "true"
    assert rows[3]["avg_class"] == "putative_amg"
    predictions = read_rows("avg-predictions.tsv")
    assert predictions[0]["supporting_databases"] == "dbcan"
    assert predictions[0]["candidate_databases"] == "pfam"
    evidence = [r for r in read_rows("detailed/avg-evidence.tsv")
                if r["database"] == "dbcan" and r["evidence_type"] == "strict_hit"]
    assert len(evidence) == 5
    assert all(r["v_score"] == "" and r["vl_score"] == "" for r in evidence)


def _phrog_outputs(monkeypatch, tmp_path, strict_ids, reference=None, **config):
    """One contig, two genes; gene1 is a candidate through its PHROG scores."""
    input_contigs = tmp_path / "contigs.fna"
    input_contigs.write_text(">contig-1\nATG\n")
    genes = [
        PredictedGene("contig-1", f"contig-1|gene{n}", 1, 30, 1, n, "ATG", "M") for n in (1, 2)
    ]

    def hit(gene, model_id, description=""):
        return AnnotationHit(
            protein_id=gene.gene_id,
            contig_id=gene.contig_id,
            database="phrog",
            model_id=model_id,
            model_accession=model_id,
            score_type="full",
            effective_score=80,
            full_score=80,
            domain_score=80,
            evalue=1e-20,
            hmm_from=1,
            hmm_to=50,
            target_from=1,
            target_to=50,
            threshold_source="phrog_score_coverage",
            threshold_value=60,
            model_name=model_id,
            model_description=description,
            model_coverage=0.5,
            protein_coverage=0.75,
        )

    relaxed = {genes[0].gene_id: hit(genes[0], "phrog_2"), genes[1].gene_id: hit(genes[1], "phrog_1")}
    strict = {genes[0].gene_id: hit(genes[0], strict_ids, "anti-restriction protein")}
    annotations = AvgAnnotationResults(
        AnnotationResults({}, {}, 2, 2, 0, best_phrog_by_protein=relaxed),
        AnnotationResults({}, {}, 1, 1, 0, best_phrog_by_protein=strict),
    )
    (tmp_path / "phrog").mkdir(exist_ok=True)
    (tmp_path / "phrog" / "annotations.tsv").write_text(
        "phrog\tcolor\tannot\tcategory\n1\t#f\tintegrase\tintegration and excision\n"
        "2\t#f\tanti-restriction protein\tmoron\n"
    )
    monkeypatch.setattr(avg, "resolve_db", lambda name: tmp_path / name)
    monkeypatch.setattr(avg, "bundle_provenance", lambda: {})
    monkeypatch.setattr(
        avg,
        "load_avg_reference",
        lambda root: reference or AvgReference(
            # Contig AVL = (1.0 + 6.0) / 2 = 3.5; gene1 has VL 1.0 and V 0.8.
            scores=[
                {"database": "phrog", "accession": "phrog_2", "v_score": "0.8", "vl_score": "1.0"},
                {"database": "phrog", "accession": "phrog_1", "v_score": "10", "vl_score": "6.0"},
            ],
            positive=[
                {"database": "phrog", "accession": "phrog_2", "proposed_class": "putative_apg", "name": "x"}
            ],
            filters=[
                {
                    "database": "phrog",
                    "accession": "phrog_1",
                    "proposed_class": "putative_apg",
                    "filter_category": "filter_essential",
                }
            ],
        ),
    )
    prediction = CacheArtifact(tmp_path / "proteins.faa", 2, True, "key", genes=genes)
    out = tmp_path / "out"
    avg.write_avg_outputs(avg.AvgConfig(input_contigs=input_contigs, output_folder=out, **config), prediction, annotations)
    lines = (out / "detailed" / "gene-annotations.tsv").read_text().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]], out


def test_phrog_alone_can_make_and_classify_a_candidate(monkeypatch, tmp_path):
    rows, out = _phrog_outputs(monkeypatch, tmp_path, "phrog_2")

    gene1, gene2 = rows
    assert gene1["rule_phrog_candidate"] == "true"
    assert gene1["rule_avg_candidate"] == "true"
    assert gene1["phrog_scaffold_avl"] == "3.5"
    assert gene1["phrog_scored_gene_count"] == "2"
    assert (gene1["phrog_id"], gene1["phrog_category"]) == ("phrog_2", "moron")
    assert (gene1["phrog_model_coverage"], gene1["phrog_protein_coverage"]) == ("0.5", "0.75")
    assert (gene1["classification_status"], gene1["avg_class"]) == ("classified", "putative_apg")
    assert gene2["rule_phrog_candidate"] == "false"
    assert gene2["phrog_id"] == ""
    assert len((out / "avg-predictions.tsv").read_text().splitlines()) == 2
    run = json.loads((out / ".phu" / "run.json").read_text())
    assert run["parameters"]["phrog"] is True
    assert run["output_schema_version"] == 6


def test_gcf_rescues_reference_supported_noncandidate(monkeypatch, tmp_path):
    rows, out = _phrog_outputs(
        monkeypatch, tmp_path, "phrog_2", gene_vl_cutoff=0
    )
    assert rows[0]["rule_avg_candidate"] == "false"
    assert rows[0]["classification_status"] == "classified"
    assert rows[0]["gcf_rescued"] == "true"
    with (out / "avg-predictions.tsv").open() as handle:
        (result,) = csv.DictReader(handle, delimiter="\t")
    assert result["avg_class"] == "putative_apg"
    assert result["candidate_databases"] == result["gene_v_score"] == ""


@pytest.mark.parametrize(
    ("reference_class", "weight", "filter_class", "expected"),
    [
        ("putative_apg", None, "putative_apg", "filtered"),
        ("putative_amg", "0.2", None, "below_amg_weight"),
    ],
)
def test_gcf_rescue_still_applies_filters_and_weight(
    monkeypatch, tmp_path, reference_class, weight, filter_class, expected
):
    reference = AvgReference(
        scores=[
            {"database": "phrog", "accession": "phrog_2", "v_score": "0.8", "vl_score": "1"},
            {"database": "phrog", "accession": "phrog_1", "v_score": "10", "vl_score": "6"},
        ],
        positive=[{"database": "phrog", "accession": "phrog_2",
                   "proposed_class": reference_class, "amg_weight": weight}],
        filters=[] if filter_class is None else [
            {"database": "phrog", "accession": "phrog_2",
             "proposed_class": filter_class, "filter_category": "filter_essential"}
        ],
    )
    rows, _ = _phrog_outputs(
        monkeypatch, tmp_path, "phrog_2", reference=reference, gene_vl_cutoff=0
    )
    assert rows[0]["gcf_rescued"] == "true"
    assert rows[0]["classification_status"] == expected


def test_gcf_does_not_rescue_without_positive_reference(monkeypatch, tmp_path):
    rows, _ = _phrog_outputs(monkeypatch, tmp_path, "phrog_1", gene_vl_cutoff=0)
    assert rows[0]["gcf_rescued"] == "false"
    assert rows[0]["classification_status"] == "not_candidate"


def test_phrog_columns_stay_in_the_tables_when_phrog_is_off(monkeypatch, tmp_path):
    input_contigs = tmp_path / "contigs.fna"
    input_contigs.write_text(">contig-1\nATG\n")
    gene = PredictedGene("contig-1", "contig-1|gene1", 1, 30, 1, 1, "ATG", "M")
    monkeypatch.setattr(avg, "resolve_db", lambda name: tmp_path / name)
    monkeypatch.setattr(avg, "bundle_provenance", lambda: {})
    monkeypatch.setattr(avg, "load_avg_reference", lambda root: AvgReference([], [], []))
    empty = AnnotationResults({}, {}, 0, 0, 0)

    avg.write_avg_outputs(
        avg.AvgConfig(input_contigs=input_contigs, output_folder=tmp_path / "out", phrog=False),
        CacheArtifact(tmp_path / "proteins.faa", 1, True, "key", genes=[gene]),
        AvgAnnotationResults(empty, empty),
    )

    header = (tmp_path / "out" / "detailed" / "gene-annotations.tsv").read_text().splitlines()[0].split("\t")
    assert {"phrog_id", "phrog_v_score", "phrog_scaffold_avl", "rule_phrog_candidate"} <= set(header)


@pytest.mark.parametrize(
    ("phrog_hit", "status", "avg_class"),
    [(None, "classified", "putative_apg"), ("phrog_1", "filtered", "")],
)
def test_a_phrog_filter_hit_vetoes_a_class_another_database_supports(
    monkeypatch, tmp_path, phrog_hit, status, avg_class
):
    """Pfam alone makes the gene an APG; a PHROG hit on the filter list blocks it."""
    input_contigs = tmp_path / "contigs.fna"
    input_contigs.write_text(">contig-1\nATG\n")
    gene = PredictedGene("contig-1", "contig-1|gene1", 1, 30, 1, 1, "ATG", "M")

    def hit(database, model_id):
        return AnnotationHit(
            protein_id=gene.gene_id,
            contig_id=gene.contig_id,
            database=database,
            model_id=model_id,
            model_accession=model_id,
            score_type="full",
            effective_score=80,
            full_score=80,
            domain_score=80,
            evalue=1e-20,
            hmm_from=1,
            hmm_to=50,
            target_from=1,
            target_to=50,
            threshold_source="test",
            threshold_value=1,
        )

    pfam = {gene.gene_id: hit("pfam", "PF00001")}
    phrog = {} if phrog_hit is None else {gene.gene_id: hit("phrog", phrog_hit)}
    annotations = AvgAnnotationResults(
        AnnotationResults(dict(pfam), {}, 1, 1, 0),
        AnnotationResults(dict(pfam), {}, 1, 1, 0, best_phrog_by_protein=phrog),
    )
    (tmp_path / "phrog").mkdir()
    (tmp_path / "phrog" / "annotations.tsv").write_text(
        "phrog\tcolor\tannot\tcategory\n1\t#f\tmajor head protein\thead and packaging\n"
    )
    monkeypatch.setattr(avg, "resolve_db", lambda name: tmp_path / name)
    monkeypatch.setattr(avg, "bundle_provenance", lambda: {})
    monkeypatch.setattr(
        avg,
        "load_avg_reference",
        lambda root: AvgReference(
            scores=[{"database": "pfam", "accession": "PF00001", "v_score": "1", "vl_score": "1"}],
            positive=[
                {"database": "pfam", "accession": "PF00001", "proposed_class": "putative_apg", "name": "x"}
            ],
            filters=[
                {
                    "database": "phrog",
                    "accession": "phrog_1",
                    "proposed_class": "putative_apg",
                    "filter_category": "filter_essential",
                }
            ],
        ),
    )
    out = tmp_path / "out"
    avg.write_avg_outputs(
        # A lone scored gene has AVL equal to its own VL, so lower the contig cutoff.
        avg.AvgConfig(input_contigs=input_contigs, output_folder=out, scaffold_avl_cutoff=0.5),
        CacheArtifact(tmp_path / "proteins.faa", 1, True, "key", genes=[gene]),
        annotations,
    )

    header, row = (line.split("\t") for line in (out / "detailed" / "gene-annotations.tsv").read_text().splitlines())
    result = dict(zip(header, row))
    assert result["rule_avg_candidate"] == "true"
    assert (result["classification_status"], result["avg_class"]) == (status, avg_class)
    assert len((out / "avg-predictions.tsv").read_text().splitlines()) == (2 if avg_class else 1)


@pytest.mark.parametrize(("ready", "phrog", "built"), [
    (True, True, []),
    (False, True, ["pfam", "kofam", "dbcan", "phrog"]),
    (False, False, ["pfam", "kofam", "dbcan"]),
])
def test_run_avg_builds_missing_binary_models_as_a_visible_step(
    monkeypatch, tmp_path, capsys, ready, phrog, built
):
    input_contigs = tmp_path / "contigs.fna"
    input_contigs.write_text(">contig-1\nATG\n")
    prediction = CacheArtifact(tmp_path / "proteins.faa", 1, True, "key")
    empty = AnnotationResults({}, {}, 0, 0, 0)
    calls = []
    monkeypatch.setattr(avg, "require_databases", lambda phrog: None)
    monkeypatch.setattr(avg, "has_binary_models", lambda name: ready)
    monkeypatch.setattr(avg, "build_binary_models", calls.append)
    monkeypatch.setattr(avg, "get_or_predict_proteins", lambda *args, **kwargs: prediction)
    monkeypatch.setattr(avg, "_write_avg_outputs", _mock_avg_outputs)
    monkeypatch.setattr(
        avg, "annotate_avg_tracks", lambda *args, **kwargs: AvgAnnotationResults(empty, empty)
    )

    avg.run_avg(avg.AvgConfig(input_contigs=input_contigs, output_folder=tmp_path / "out", phrog=phrog))

    assert calls == built
    output = capsys.readouterr()
    assert ("Building fast-loading models" in output.out + output.err) == bool(built)


def test_new_output_layout_has_the_user_facing_files(monkeypatch, tmp_path):
    rows, out = _phrog_outputs(monkeypatch, tmp_path, "phrog_2")

    header, row = (
        line.split("\t") for line in (out / "avg-predictions.tsv").read_text().splitlines()
    )
    prediction = dict(zip(header, row))
    assert header == list(avg.PREDICTION_COLUMNS)
    assert prediction["avg_class"] == "putative_apg"
    assert prediction["function"] == "x"
    assert prediction["supporting_databases"] == "phrog"
    assert prediction["supporting_models"] == "phrog_2"
    assert prediction["candidate_databases"] == "phrog"
    assert (prediction["gene_vl_score"], prediction["contig_avl"]) == ("1.0", "3.5")
    assert prediction["phrog_id"] == "phrog_2"

    header, row = (
        line.split("\t") for line in (out / "contig-summary.tsv").read_text().splitlines()
    )
    summary = dict(zip(header, row))
    assert header == list(avg.SUMMARY_COLUMNS)
    assert (summary["contig"], summary["genes"], summary["genes_scored"]) == ("contig-1", "2", "2")
    assert (summary["phrog_avl"], summary["phrog_scored_genes"]) == ("3.5", "2")
    assert (summary["candidates"], summary["predictions"], summary["putative_apg"]) == ("1", "1", "1")

    assert (out / "avg-proteins.faa").read_text() == ">contig-1|gene1 putative_apg x\nM\n"
    assert (out / "detailed" / "filtered-candidates.tsv").read_text().splitlines() == [
        "\t".join(avg.FILTERED_COLUMNS)
    ]

    info = (out / "output-info.txt").read_text()
    assert "Predicted AVGs:      1 (0 metabolic, 1 physiological, 0 regulatory)" in info
    for column in avg.PREDICTION_COLUMNS:
        assert f"\n{column}" in info
    assert "avg-predictions.tsv" in info

    run = json.loads((out / ".phu" / "run.json").read_text())
    assert run["output_counts"]["avg-predictions.tsv"] == 1
    assert run["output_counts"]["detailed/gene-annotations.tsv"] == 2
    assert run["output_counts"]["avg-proteins.faa"] == 1


def test_an_unclassified_candidate_lands_in_the_filtered_table_with_its_reason(
    monkeypatch, tmp_path
):
    # phrog_1 matches no positive reference, so the candidate gets no class.
    rows, out = _phrog_outputs(monkeypatch, tmp_path, "phrog_1")

    assert (out / "avg-predictions.tsv").read_text().splitlines()[1:] == []
    header, row = (
        line.split("\t")
        for line in (out / "detailed" / "filtered-candidates.tsv").read_text().splitlines()
    )
    filtered = dict(zip(header, row))
    assert filtered["protein_id"] == "contig-1|gene1"
    assert filtered["status"] == "unclassified_candidate"
    assert filtered["reason"] == "no_supported_class"
    assert filtered["candidate_databases"] == "phrog"


@pytest.mark.parametrize(("env", "expected"), [("on", True), ("off", False)])
def test_run_avg_honours_phu_cache_off(monkeypatch, tmp_path, env, expected):
    input_contigs = tmp_path / "contigs.fna"
    input_contigs.write_text(">contig-1\nATG\n")
    seen = {}

    def fake_predict(*args, **kwargs):
        seen["use_cache"] = kwargs["use_cache"]
        return CacheArtifact(
            proteins_path=tmp_path / "proteins.faa",
            protein_count=0,
            cache_hit=False,
            cache_key="",
        )

    monkeypatch.setenv("PHU_CACHE", env)
    monkeypatch.setattr(avg, "require_databases", lambda phrog: None)
    monkeypatch.setattr(avg, "has_binary_models", lambda name: True)
    monkeypatch.setattr(avg, "get_or_predict_proteins", fake_predict)
    monkeypatch.setattr(avg, "_write_avg_outputs", _mock_avg_outputs)
    monkeypatch.setattr(
        avg,
        "annotate_avg_tracks",
        lambda *args, **kwargs: AvgAnnotationResults(
            AnnotationResults({}, {}, 0, 0, 0), AnnotationResults({}, {}, 0, 0, 0)
        ),
    )

    avg.run_avg(avg.AvgConfig(input_contigs=input_contigs, output_folder=tmp_path / "out"))

    assert seen["use_cache"] is expected


@pytest.mark.parametrize("inside_output", [True, False])
def test_write_avg_outputs_publishes_explicit_current_hits(
    monkeypatch, tmp_path, inside_output
):
    contigs = tmp_path / "contigs.fna"
    contigs.write_text(">contig-1\nATG\n")
    out = tmp_path / "out"
    detailed = out / "detailed"
    detailed.mkdir(parents=True)
    targets = [detailed / f"hmm-hits-{track}.tsv.gz" for track in ("relaxed", "strict")]
    for path in targets:
        path.write_bytes(b"old hits")
    sources = (
        targets if inside_output else [tmp_path / "relaxed.gz", tmp_path / "strict.gz"]
    )
    for path, content in zip(sources, (b"current relaxed", b"current strict")):
        path.write_bytes(content)
    monkeypatch.setattr(avg, "_write_avg_outputs", _mock_avg_outputs)

    avg.write_avg_outputs(
        avg.AvgConfig(input_contigs=contigs, output_folder=out, keep_hits=True),
        None,
        None,
        relaxed_all_hits_path=sources[0],
        strict_all_hits_path=sources[1],
    )

    assert [path.read_bytes() for path in targets] == [
        b"current relaxed",
        b"current strict",
    ]
    assert (out / ".phu" / "run.json").exists()


def test_write_avg_outputs_removes_stale_hits_when_not_retained(monkeypatch, tmp_path):
    contigs = tmp_path / "contigs.fna"
    contigs.write_text(">contig-1\nATG\n")
    out = tmp_path / "out"
    detailed = out / "detailed"
    detailed.mkdir(parents=True)
    stale = [detailed / f"hmm-hits-{track}.tsv.gz" for track in ("relaxed", "strict")]
    for path in stale:
        path.write_bytes(b"stale")
    monkeypatch.setattr(avg, "_write_avg_outputs", _mock_avg_outputs)

    avg.write_avg_outputs(
        avg.AvgConfig(input_contigs=contigs, output_folder=out), None, None
    )

    assert all(not path.exists() for path in stale)
    assert (out / ".phu" / "run.json").exists()


def test_write_avg_outputs_requires_current_hit_sources(tmp_path):
    contigs = tmp_path / "contigs.fna"
    contigs.write_text(">contig-1\nATG\n")
    out = tmp_path / "out"
    manifest = out / ".phu" / "run.json"
    manifest.parent.mkdir(parents=True)
    manifest.write_text("previous")
    keep = avg.AvgConfig(input_contigs=contigs, output_folder=out, keep_hits=True)
    discard = avg.AvgConfig(input_contigs=contigs, output_folder=out)
    existing = tmp_path / "relaxed.gz"
    existing.write_bytes(b"current")

    with pytest.raises(ValueError, match="both current-run"):
        avg.write_avg_outputs(keep, None, None, relaxed_all_hits_path=existing)
    with pytest.raises(FileNotFoundError, match="All-hit file not found"):
        avg.write_avg_outputs(
            keep,
            None,
            None,
            relaxed_all_hits_path=existing,
            strict_all_hits_path=tmp_path / "missing.gz",
        )
    with pytest.raises(ValueError, match="require keep_hits"):
        avg.write_avg_outputs(discard, None, None, relaxed_all_hits_path=existing)
    assert manifest.read_text() == "previous"


def test_write_avg_outputs_failure_does_not_publish_staged_hits(monkeypatch, tmp_path):
    contigs = tmp_path / "contigs.fna"
    contigs.write_text(">contig-1\nATG\n")
    out = tmp_path / "out"
    detailed = out / "detailed"
    detailed.mkdir(parents=True)
    hits = [detailed / f"hmm-hits-{track}.tsv.gz" for track in ("relaxed", "strict")]
    for path in hits:
        path.write_bytes(b"current")
    manifest = out / ".phu" / "run.json"
    manifest.parent.mkdir()
    manifest.write_text("previous")

    def fail(*args, **kwargs):
        raise RuntimeError("writing failed")

    monkeypatch.setattr(avg, "_write_avg_outputs", fail)
    with pytest.raises(RuntimeError, match="writing failed"):
        avg.write_avg_outputs(
            avg.AvgConfig(input_contigs=contigs, output_folder=out, keep_hits=True),
            None,
            None,
            relaxed_all_hits_path=hits[0],
            strict_all_hits_path=hits[1],
        )
    assert [path.read_bytes() for path in hits] == [b"current", b"current"]
    assert not manifest.exists()
