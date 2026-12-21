"""The phu-db bundle this phu release installs.

phu-db-0.5.0, Zenodo record 25308600 (https://doi.org/10.5281/zenodo.25308600),
built by phu-db-prep 0.5.0. The vendored phu/data/phu-db.json is the manifest
inside that tarball; its digest is pinned here too.
"""

from phu.db.bundle import BundlePins

PRODUCTION_PINS = BundlePins(
    url="https://zenodo.org/records/25308600/files/phu-db.tar.gz",
    sha256="599d87a6f96711df6f5e8fa0ac603d742c5d7d657c5047a36eca114546d933a4",
    size=3225978596,
    bundle_version="phu-db-0.5.0",
    manifest_sha256="338a40c436e851949d84123aea3301604c5bfe323fe15182861574c9582d0d81",
    expected_members=frozenset(
        {
            "phu-db/phu-db.json",
            "phu-db/pfam/profiles.hmm",
            "phu-db/kofam/profiles.hmm",
            "phu-db/kofam/ko_list.tsv",
            "phu-db/dbcan/profiles.hmm",
            "phu-db/dbcan/family_substrate.tsv",
            "phu-db/dbcan/pul_rules.tsv",
            "phu-db/avg/v_scores.tsv",
            "phu-db/avg/positive_amg.tsv",
            "phu-db/avg/positive_apg.tsv",
            "phu-db/avg/positive_areg.tsv",
            "phu-db/avg/filters_amg.tsv",
            "phu-db/avg/filters_apg.tsv",
            "phu-db/avg/filters_areg.tsv",
            "phu-db/phrog/profiles.hmm",
            "phu-db/phrog/msa_a3m.tar.gz",
            "phu-db/phrog/annotations.tsv",
            "phu-db/ecod/profiles.hmm",
            "phu-db/ecod/msa_a3m.tar.gz",
            "phu-db/ecod/sequences.fa",
            "phu-db/ecod/families.tsv",
            "phu-db/ecod/domains.tsv",
        }
    ),
)
