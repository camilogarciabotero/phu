# Databases and Provenance

phu searches six reference databases: Pfam, KOfam, dbCAN, PHROG, ECOD and
the CheckAMG tables for auxiliary viral genes (AVG). They come as one pinned,
checksummed bundle, `phu-db`, which phu installs the first time a command
needs it. You can also install it ahead of time with
[`phu dbs prepare`](#installing-ahead-of-time).

| Command | Uses |
| --- | --- |
| `phu screen` | Pfam, KOfam, PHROG, ECOD, dbCAN |
| `phu jack --phrog` | PHROG (as seeds) |
| `phu phrogs` | PHROG annotations |
| `phu avger` | Pfam, KOfam, PHROG, dbCAN and the AVG tables |
| `phu cluster`, `phu normalize-lineage` | none |

## Installing ahead of time

```bash
phu dbs prepare
```

This downloads [phu-db-0.5.0](https://doi.org/10.5281/zenodo.25308600) from
Zenodo, verifies and installs it, then prints where it is and which upstream
releases it holds. `phu dbs prepare --help` shows the version and download URL
pinned by your PHU installation.

Preparing the bundle ahead of time is optional, but useful on a login node:
compute jobs then neither download nor wait for each other. If the bundle is
already installed, the command checks it rather than downloading it again.

| Option | Effect |
| --- | --- |
| `--bundle PATH` | Install from a pre-downloaded `phu-db.tar.gz` instead of downloading (same as `PHU_DB_BUNDLE`). |
| `--verify` | Re-hash every installed file and reinstall if any check fails (same as `PHU_DB_VERIFY=1`). |
| `--connections N` | Download `N` parts of the bundle at once, from 1 to 16 (default 8; same as `PHU_DB_CONNECTIONS`). |

The bundle always holds all six databases, so database names given to
`phu dbs prepare` are accepted and ignored.

## What happens on first use

`phu dbs prepare`, or the first database-backed command if you skipped it:

1. Checks free disk space. Allow **23 GB** for a download and install: the
   3.23 GB archive plus 18.2 GB of unpacked databases and a 5% margin.
   PHU removes the archive it downloaded after installation. Allow **25 GB**
   for the installed databases and their [fast-loading models](#offline-and-hpc-use).
2. Downloads `phu-db.tar.gz` (about 3.23 GB) from Zenodo, or uses a local copy
   if [`PHU_DB_BUNDLE`](#offline-and-hpc-use) is set.
3. Verifies the tarball's exact size and SHA-256 against the values pinned in
   this PHU release. A mismatch stops the install; nothing is used.
4. Unpacks it after checking every member (no links, devices or paths that
   escape the install folder), then verifies every database file's size,
   SHA-256 and record count.
5. Moves the finished tree into place in one step, so an interrupted install
   never leaves a half-installed database behind.

PHU prints what it downloads, how large it is and where it goes. The bundle
is downloaded in several parts at once and an interrupted download continues
where each part stopped. While it downloads, a terminal shows a spinner with a progress bar, the speed and the
time left; a log file (for example a SLURM job's) gets one line per 10%. Later runs
only check file sizes, and line counts of the small tables, which takes a
moment, and do not download again.

If several jobs start at once against the same database folder, the first one
installs and the others wait for it, then reuse its result.

## Where databases are installed

| Setting | Location |
| --- | --- |
| `PHU_DB_FOLDER` set | `$PHU_DB_FOLDER` |
| otherwise, `XDG_DATA_HOME` set | `$XDG_DATA_HOME/phu/db` |
| otherwise | `~/.local/share/phu/db` |

Inside that folder:

```text
phu-db/
  phu-db-0.5.0/
    installed.json        # source, tarball SHA-256, install time
    phu-db.json           # the bundle manifest: upstream URLs, digests, steps
    pfam/  profiles.hmm
    kofam/ profiles.hmm, ko_list.tsv
    dbcan/ profiles.hmm, family_substrate.tsv, pul_rules.tsv
    avg/   v_scores.tsv, positive_{amg,apg,areg}.tsv, filters_{amg,apg,areg}.tsv
    phrog/ profiles.hmm, msa_a3m.tar.gz, annotations.tsv
    ecod/  profiles.hmm, msa_a3m.tar.gz, sequences.fa, families.tsv, domains.tsv
```

When a new PHU release pins a newer bundle, it installs the new version beside
the old one. PHU never deletes other versions, because another PHU release
sharing the folder may still be using them; remove an old `phu-db-<version>/`
folder yourself once nothing needs it.

## Environment variables

| Variable | Effect |
| --- | --- |
| `PHU_DB_FOLDER` | Install root (see above). |
| `PHU_DB_BUNDLE` | Path to a pre-downloaded `phu-db.tar.gz`. It is verified exactly like a download, and PHU never deletes it. |
| `PHU_DB_CONNECTIONS` | How many parts of the bundle to download at once, from 1 to 16 (default 8). Zenodo limits the speed of each connection, so several parts at once download several times faster. Use `1` for a single connection. |
| `PHU_DB_VERIFY=1` | Re-hash every installed file of every database on this run instead of checking sizes only, and discard the indexes and per-model files PHU built from them (they are rebuilt on next use). Reads about 18.2 GB, so use it when you suspect corruption, not routinely. A failed check reinstalls. |

## Offline and HPC use

Compute nodes often have no internet access, or many jobs would download the
same bundle at once. Download it once and point PHU at it:

```bash
# On a node with internet access: get phu-db.tar.gz for phu-db-0.5.0 from
# https://doi.org/10.5281/zenodo.25308600.
export PHU_DB_FOLDER=/shared/project/phu-db      # on a shared filesystem
phu dbs prepare --bundle /shared/project/phu-db.tar.gz   # installs once
phu screen PF00001 -i contigs.fna                 # every job reuses the install
```

Install once on a shared filesystem and every job reuses the same tree. The
install lock is released as soon as a job exits, even if it is killed. On
network filesystems without `flock` support, PHU uses a lock directory
instead. A running install re-stamps it every minute, and PHU clears one that
a killed job left without a stamp for six hours.

PHU builds a small index and per-model files for each database the first time
it is queried, and keeps them beside the database files. `phu dbs
prepare` also writes a binary copy of each model file `phu avger` searches
(`profiles.h3m` for Pfam, KOfam, PHROG and dbCAN), which loads
in seconds where the text file takes minutes. Building them takes a few
minutes and is shown as its own step. If you skip `phu dbs prepare`, the first
`phu avger` run builds them, as a step named "Building fast-loading models
(one time)". The copies are rebuilt
automatically if the database or pyhmmer changes; if they cannot be written,
PHU reads the text files instead. If the install is
read-only for you (for example one a colleague or an administrator installed),
PHU keeps them in your own cache folder instead (`PHU_CACHE_DIR`, default
`~/.cache/phu`), so a shared read-only install works as is.

If the tarball does not match the version this PHU release pins, PHU refuses
it and says so. Download the version named in the error.

## What the bundle contains

`phu-db-0.5.0` contains these pinned upstream releases. PHU records them in
each run's provenance.

| Database | Used by | Upstream release | Files |
| --- | --- | --- | --- |
| `pfam` | `screen`, `avger` | Pfam 39.0 (CC0-1.0) | `profiles.hmm` (53,275 models) |
| `kofam` | `screen`, `avger` | KOfam, genome.jp archive 2026-07-02 | `profiles.hmm`, `ko_list.tsv` (KO thresholds) |
| `dbcan` | `screen`, `avger` | dbCAN HMMdb V15; dbCAN-PUL substrate table 12-12-2023; dbCAN-PUL workbook snapshot of 2026-09-30 | `profiles.hmm`, `family_substrate.tsv`, `pul_rules.tsv` |
| `avg` | `avger` | CheckAMG v1.1.1 reference tables | V-scores, AMG/APG/AReG positive tables and filter tables |
| `phrog` | `screen`, `jack`, `phrogs`, `avger` | PHROGs v4 (CC-BY-4.0) | `profiles.hmm` (38,880 models), `msa_a3m.tar.gz` (38,880 alignments), `annotations.tsv` |
| `ecod` | `screen` | ECOD v295.2, F70 representatives (CC-BY-4.0) | `profiles.hmm` (32,041 models), `msa_a3m.tar.gz` (32,041 alignments), `sequences.fa`, `families.tsv`, `domains.tsv` |

PHROGs is published as HH-suite profiles and MMseqs2 databases, which HMMER
cannot search. The PHROG models in the bundle were built from the official
per-PHROG alignments with pyhmmer, using the default `hmmbuild` settings, one
model per PHROG, named `phrog_1` to `phrog_38880`.

`phrog/msa_a3m.tar.gz` holds the same per-PHROG alignments as A3M files
(`a3m/phrog_<n>.a3m`), for searching PHROGs with HH-suite or MMseqs2. The
upstream alignments already mark insert columns in lowercase; the A3M files
keep those states and only drop the gap padding in insert columns. phu itself
does not read this file.

ECOD (Evolutionary Classification of protein Domains) publishes no HMMs or
alignments. The bundle has one model per F-group (family), named by its id
(`2004.1.1.5`; `phu screen` reports it as `ecod:2004.1.1.5`), built with
default `hmmbuild` settings from a FAMSA alignment of the family's F70
representatives (ECOD's domains clustered at 70% identity), from experimental
and predicted structures alike. Domains classified only to the T level are left
out. `ecod/msa_a3m.tar.gz` holds those alignments as `a3m/<f_id>.a3m`, with the
model's own match columns. `sequences.fa` holds the 691,203 member sequences
with ECOD's headers (`uid|ecod_domain_id|f_id`); `families.tsv` gives each
family's F, T, H and X ids and names, architecture, Pfam accessions and member
counts; `domains.tsv` gives each member's source (`pdb`, `afdb`, `epp` or
`uniparc`) and accession. The ECOD sequences come from a Zenodo mirror
(doi:10.5281/zenodo.24291646) of ECOD's own release files; cite ECOD:
Schaeffer RD, et al. *Nucleic Acids Res.* 2025, doi:10.1093/nar/gkae1029.

The bundle's own manifest, `phu-db.json`, lists every upstream URL, SHA-256,
byte size, license and record count, and the exact preparation steps that turn
each upstream download into the installed file.

## Provenance

Each run writes the database provenance into the `.phu/` folder of its output
folder: the bundle version, the tarball SHA-256 and each database's upstream
release. `avger`, `screen --all-cazymes` and `screen --all-puls` write it to
`.phu/run.json`; other `screen` queries that name Pfam, KOfam or dbCAN models
write it to `.phu/query.json`, with the SHA-256 of each database file used.
Keep these files with your results.

## Citation

Cite the bundle version you used:

> García-Botero C. *Phu Databases*, version phu-db-0.5.0. Zenodo.
> <https://doi.org/10.5281/zenodo.25308600>

For other bundle versions, see the [Zenodo record series](https://doi.org/10.5281/zenodo.19503347).

Also cite the upstream databases your analysis relied on, following each
project's own citation guidance:

- Pfam: Mistry J, et al. *Nucleic Acids Res.* 2021;49(D1):D412–D419.
- ECOD: Schaeffer RD, et al. *Nucleic Acids Res.* 2025.
  doi:10.1093/nar/gkae1029.
- PHROGs: Terzian P, et al. *NAR Genom. Bioinform.* 2021;3(3):lqab067.
- KOfam, dbCAN and CheckAMG: see their project pages.

## Upgrading from PHU 0.9.x and earlier

Earlier releases downloaded each database separately and managed them with
`phu dbs`. `phu dbs prepare` remains and now installs the single bundle. The
`list`, `status`, `refresh` and `remove` subcommands are gone; they only print
a notice pointing to `phu dbs prepare`.

PHU no longer reads the old per-database folders in `PHU_DB_FOLDER` (`pfam/`,
`kofam/`, `dbcan/`, `avg/` and `vscore/`) and never deletes them. Once the
bundle is installed you can remove them yourself to free about 10 GB; the
bundle lives in `phu-db/` beside them.
