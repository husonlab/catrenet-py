---
title: Publishing a release
nav_order: 6
---

# Publishing a release

For maintainers. The package is built with [hatchling](https://hatch.pypa.io). Its version is in
`src/catrenet/_version.py`, and nowhere else.

## Once, before the first release

1. Create the repository `husonlab/catrenet-py` on GitHub and push `main`. If it gets another name, change the
   URLs in `pyproject.toml`, `README.md`, `docs/_config.yml` and `conda/meta.yaml`.
2. Check that the name `catrenet` is free on [PyPI](https://pypi.org/project/catrenet/) and on
   [TestPyPI](https://test.pypi.org/project/catrenet/). If it is taken, change `name` in `pyproject.toml` (the
   name to import stays `catrenet`).
3. Set up trusted publishing, so that no password or token is needed. On PyPI, under *Your account → Publishing*,
   add a pending publisher with: PyPI project name `catrenet`, owner `husonlab`, repository `catrenet-py`,
   workflow `publish.yml`, environment `pypi`. Do the same on TestPyPI with the environment `testpypi`.
4. In the settings of the GitHub repository, create the environments `pypi` and `testpypi`. Adding a required
   reviewer to `pypi` means that every upload must be confirmed.
5. For the documentation, switch on GitHub Pages in the settings of the repository: *Deploy from a branch*,
   branch `main`, folder `/docs`.

## A release

1. Set the version in `src/catrenet/_version.py`, and write `release-notes/vX.Y.Z.md`.
2. Run the tests, build, and check:

   ```bash
   python -m pytest
   ```

   ```bash
   rm -rf dist && python -m build && python -m twine check --strict dist/*
   ```

3. Commit and push. Wait for the tests on GitHub.
4. Optionally try the upload on TestPyPI: on GitHub, *Actions → publish → Run workflow*. Then, in a new
   environment:

   ```bash
   pip install --index-url https://test.pypi.org/simple/ catrenet
   ```

5. Run the release script:

   ```bash
   scripts/release.sh X.Y.Z
   ```

   It checks that the release notes exist, that the version file is set to this version, that the tests have
   passed and that there is no such release yet. It then shows what it will do, asks for confirmation, creates
   the tag `vX.Y.Z` and publishes a release on GitHub with the release notes as its text. Publishing the release
   runs the workflow `publish`, which builds the distributions, tests the wheel, and uploads to PyPI. With
   `DRY_RUN=1` in front, the script only checks.

A version can be uploaded to PyPI only once. If something is wrong with a release, publish the next version.

To upload by hand instead, with an API token of PyPI: `python -m twine upload dist/*`.

## conda

The recipe is `conda/meta.yaml`. It builds from the sdist on PyPI, so the release on PyPI comes first. The
package is pure Python without dependencies, so one `noarch` package serves all platforms.

**conda-forge** (suggested, as the package is of use outside of bioinformatics, too):

1. Fork [conda-forge/staged-recipes](https://github.com/conda-forge/staged-recipes), and copy `conda/meta.yaml`
   to `recipes/catrenet/meta.yaml`.
2. Set `sha256` to that of the sdist, which PyPI shows under *Download files → view hashes*, or:

   ```bash
   shasum -a 256 dist/catrenet-0.1.0.tar.gz
   ```

3. Set `recipe-maintainers` to the GitHub names of the people who will maintain the package.
4. Open a pull request. After it is merged, conda-forge creates the repository `catrenet-feedstock`, and a bot
   opens a pull request there for every later release on PyPI.

Then: `conda install -c conda-forge catrenet`.

**bioconda**, as an alternative: fork [bioconda-recipes](https://github.com/bioconda/bioconda-recipes), copy the
recipe to `recipes/catrenet/meta.yaml`, add `run_exports` as bioconda asks for, and open a pull request.

To try the recipe before that:

```bash
conda build conda
```

## When the CatReNet program changes

The tests compare with results of the program that are stored in `tests/golden`. When an algorithm or the file
format of the program changes, port the change, compute the expected results again with the program, and say in
`docs/compatibility.md` and in the release notes which version of the program the package corresponds to.

The 189 system files in `tests/golden/systems` are the output of

```bash
catrenet-tool -c <computation> -i <example>.crs -o <example>.<computation>.txt
```

for the 15 small examples and the prokaryotic network, and the polymer files in `tests/golden/polymer` are the
output of the `polymer-tool`.
