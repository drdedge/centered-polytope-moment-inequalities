# Preparing the research website files

The generator reads the checked-out GitHub release. It writes only `manuscript.html`, `manuscript.md` and `publication.json` in the selected output directory. The website independently checks the six file hashes, GitHub release, manuscript, author, licence and Zenodo deposit. The website derives dates, history and the DOI of the specific version after Zenodo archives the release.

## Preparing a revision

1. Update the manuscript, PDF, bibliography, verification files and checksums together. Run the exact replays in the repository README. Check the title, author, licence and ORCID in the manuscript, `CITATION.cff` and `.zenodo.json`. Use the stable tag without its leading `v` in the CFF version and the UTC release date for `date-released`.
2. If the TeX changes, compare the new manuscript with the previous release. Review the plain-language summary, question, contributions, limitations, verification instructions and results in [reviewed.json](reviewed.json). Keep result IDs stable. Each result's `label` must be the TeX label immediately after its theorem environment opens. The generator locates the proof and its line numbers at the tagged commit. If a result has been withdrawn, coordinate a correction on the website so the old link remains informative.
3. Review any new expressions in the abstract and AI declaration. The generator reads both sections directly from the manuscript. The `notation` map supplies their accessible plain-text mathematics using the expanded TeX from Pandoc. An unknown expression stops generation. After reviewing these fields, set `manuscript_sha256` to the new TeX digest in `SHA256SUMS.txt`. A checksum binds the editorial text to the file and cannot establish correctness of a proof.
4. Run the tests below. Inspect the rendered manuscript against the released typesetting, especially numbering, links, equations, references and disclosure. This converter follows the current amsart layout with section-local theorem numbering, continuous equation numbering and one table. Changes to those conventions require checking the conversion rules.
5. Include the reviewed changes in the same commit as the paper. Use a stable GitHub release with a tag of the form `vX.Y.Z`. Keep the concept DOI in the CFF file. The deposit for a revision may be pending when these assets are generated.

## Local checks

Use Python 3.12, PyYAML 6.0.3, Git, Poppler's `pdftotext` and Pandoc 3.1.11.1. Run from the repository root.

```sh
python -m unittest discover -s publication -v
```

The tests simulate the tag during development. To reproduce the release assets locally, check out the clean tagged commit, fetch its tag ref and use an empty output directory.

```sh
python publication/generate.py --tag "$(git describe --tags --exact-match HEAD)" \
  --pdf paper_b_moment_inequalities.pdf --out ./publication-output
```

The command checks that the local tag resolves to HEAD. It does not create releases, publish files or submit a paper. If conversion or scientific review fails, resolve the reported problem before publishing any of the three assets. The website retains the last validated record during a failed reconciliation.

## Automatic publication

Publish a normal stable GitHub release from the reviewed, merged commit. [Publication assets](../.github/workflows/publication.yml) runs on the published event and attaches the three files to that existing release. It uses the tracked PDF and checksums. The website checks releases daily. It retains its last verified edition until validation succeeds.

For a read-only rehearsal choose **Actions → Publication assets → Run workflow**. This runs tests and exports the latest stable public version twice using its tagged tooling or the first reviewed exporter for legacy tags. Only a published release event can run the attachment job. Existing files must match by SHA-256. A failed run can be retried without overwriting assets. For immutable releases, generate and attach the files to the draft before publishing. Releases created by another workflow using the default GitHub token do not trigger a published event.
