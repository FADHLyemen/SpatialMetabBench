# Zenodo DOI checklist (for the authors)

GitHub release `v0.2.0` exists but has **no DOI** yet: Zenodo archives only releases published *after* the GitHub–Zenodo
integration is switched on for the repository. Follow these steps once.

## 1. Edit the placeholder metadata (before archiving)
- [ ] `.zenodo.json`: replace the `creators` placeholders (`<Surname1>, <Given names 1>`, affiliations, ORCIDs) with the real
      author list, in citation order. Zenodo takes the record metadata from this file, **not** from `CITATION.cff`.
- [ ] `.zenodo.json`: remove the `notes` field (it says the metadata are placeholders). Optionally add the manuscript as a
      related identifier (`{"identifier": "<manuscript DOI>", "relation": "isSupplementTo", "scheme": "doi"}`).
- [ ] `CITATION.cff`: replace the same author placeholders and the `preferred-citation` placeholders (title, journal, DOI).
- [ ] Check that `.zenodo.json` is valid JSON (`python -m json.tool .zenodo.json`). An invalid file makes Zenodo fall back to
      default metadata (the GitHub owner as the only creator).

## 2. Switch on the GitHub–Zenodo integration
- [ ] Sign in at https://zenodo.org with the GitHub account that owns the repository (or link GitHub under *Account → Linked
      accounts*).
- [ ] Open https://zenodo.org/account/settings/github/, press *Sync now*, and switch **On** the toggle next to
      `SpatialMetabBench`.
- [ ] If the repository is moved to an organisation later, the organisation owner must authorise Zenodo for that organisation.

## 3. Re-release to mint the DOI
- [ ] Commit the metadata edits from step 1 on `main` and bump the version to **0.2.1** in `pyproject.toml`,
      `src/spatialmetabbench/__init__.py`, `CITATION.cff` (`version`, `date-released`) and `.zenodo.json` (`version`);
      add a `0.2.1` entry to `CHANGELOG.md` ("metadata-only release for Zenodo archiving; code identical to 0.2.0").
- [ ] Tag and publish a GitHub **Release** (a bare tag is not enough): `git tag -a v0.2.1 -m "v0.2.1" && git push origin v0.2.1`,
      then *Releases → Draft a new release → v0.2.1 → Publish*. Attach the same example-bundle tarball
      (`smb_example_desi_visium_godfrey2025_v0.1.0.tar.gz`, unchanged, SHA256
      `06a3f664a412d7c385045e1b2415aed071dd651f86d2271ba1e6d5d08d89bd41`) if you want it in the GitHub release; Zenodo archives the
      source zip only. For a DOI that covers the bundle as well, upload the tarball as a separate Zenodo *dataset* record (licence
      CC BY 4.0) and link it with `isSupplementTo`.
- [ ] Within a few minutes Zenodo shows the new record under *Account → GitHub*. Note **two** DOIs:
      the **concept DOI** (all versions; use this one in the paper) and the **version DOI** (v0.2.1 only).

## 4. Propagate the DOI
- [ ] `README.md`: replace both `10.5281/zenodo.XXXXXXX` placeholders in the DOI badge with the concept DOI.
- [ ] `CITATION.cff`: un-comment `doi:` and set it to the concept DOI. Optionally add an `identifiers:` list with both DOIs.
- [ ] `.zenodo.json`: nothing to change (Zenodo assigns the DOI).
- [ ] Commit ("docs: add Zenodo DOI") on `main`. No new release is needed for this README/CFF change; the next release will
      carry it.
- [ ] Manuscript: cite the software as *SpatialMetabBench v0.2.1, Zenodo, doi:<concept DOI>* in the Code-availability
      statement and in the reference list. Give the GitHub URL https://github.com/FADHLyemen/SpatialMetabBench and the example
      bundle (release asset or the Zenodo dataset DOI). State that benchmark-v2.0 numbers are reproduced exactly by
      `tests/test_reproduce_canonical.py`.
- [ ] Record the DOIs in the project's `docs/decisions_log.md`.

## 5. Checks after minting
- [ ] The DOI resolves (https://doi.org/<concept DOI>) and the Zenodo record lists the correct authors, licence MIT, version 0.2.1.
- [ ] The badge in the GitHub README renders.
- [ ] GitHub shows "Cite this repository" (from `CITATION.cff`) with the DOI.
