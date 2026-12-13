#!/usr/bin/env bash
#
# release.sh Copyright (C) 2026 Daniel H. Huson
#
#  (Some files contain contributions from other authors, who are then mentioned separately.)
#
#  This program is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program.  If not, see <http://www.gnu.org/licenses/>.
#
#
# Publish a release of the catrenet Python package.
#
#   scripts/release.sh <version>          e.g. scripts/release.sh 0.1.1
#
# The script works through the GitHub API (gh), on what has been pushed to the
# default branch. It verifies that the release can be made (release notes
# present, version file set, tests passed, no existing release), tags the
# default-branch HEAD as v<version>, and publishes a GitHub release with the
# release notes as its text. Publishing the release starts the workflow
# publish.yml, which builds the package, tests it, and uploads it to PyPI.
#
#   DRY_RUN=1      run all checks and print the plan, but change nothing
#   YES=1          skip the confirmation prompt (for non-interactive use)
#   SKIP_TESTS=1   release even if the tests have not passed for the commit

set -euo pipefail

usage() {
    echo "Usage: $0 <version>"
    echo "Example: $0 0.1.1"
    echo ""
    echo "  DRY_RUN=1     check only, make no changes"
    echo "  YES=1         skip the confirmation prompt"
    echo "  SKIP_TESTS=1  do not require that the tests have passed"
    exit "${1:-1}"
}

[[ "${1:-}" == "-h" || "${1:-}" == "--help" ]] && usage 0
[[ $# -eq 1 ]] || usage 1

VERSION="$1"
TAG="v$VERSION"
PACKAGE="catrenet"
VERSION_FILE="src/catrenet/_version.py"
NOTES_FILE="release-notes/$TAG.md"
TESTS_WORKFLOW="ci.yml"
PUBLISH_WORKFLOW="publish.yml"

# versions as PyPI accepts them: 0.1.1, 0.2, 0.2.0rc1, 0.2.0.dev1, 0.1.1.post1
if [[ ! "$VERSION" =~ ^[0-9]+(\.[0-9]+){1,2}((a|b|rc)[0-9]+|\.dev[0-9]+|\.post[0-9]+)?$ ]]; then
    echo "Error: version does not look valid: $VERSION" >&2
    exit 1
fi
PRERELEASE=false
[[ "$VERSION" =~ (a|b|rc|\.dev)[0-9]+$ ]] && PRERELEASE=true

command -v gh >/dev/null || { echo "Error: gh (GitHub CLI) not found" >&2; exit 1; }

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO="$(cd "$REPO_ROOT" && gh repo view --json nameWithOwner -q .nameWithOwner)"

raw_file() { # raw_file <path> <ref>: the content of a file on GitHub
    gh api "repos/$REPO/contents/$1?ref=$2" -H "Accept: application/vnd.github.raw" 2>/dev/null
}

# --- preconditions (read-only) ---

DEFAULT_BRANCH="$(gh api "repos/$REPO" --jq .default_branch)"
SRC_SHA="$(gh api "repos/$REPO/commits/$DEFAULT_BRANCH" --jq .sha)"

# 1. Release notes must exist on the default branch.
if ! NOTES="$(raw_file "$NOTES_FILE" "$DEFAULT_BRANCH")"; then
    echo "Error: release notes missing in $REPO: $NOTES_FILE" >&2
    echo "       Create and push it on '$DEFAULT_BRANCH' first." >&2
    exit 1
fi

# 2. There must be no release with this tag yet.
if gh release view "$TAG" --repo "$REPO" >/dev/null 2>&1; then
    echo "Error: release $TAG already exists in $REPO." >&2
    echo "       A version can be uploaded to PyPI only once: release the next version instead." >&2
    exit 1
fi

# 3. Source tag: reuse if it already exists, otherwise create it at HEAD.
TAG_EXISTS=false
REF="$DEFAULT_BRANCH"
if gh api "repos/$REPO/git/ref/tags/$TAG" >/dev/null 2>&1; then
    TAG_EXISTS=true
    REF="$TAG"
    SRC_SHA="$(gh api "repos/$REPO/commits/$TAG" --jq .sha)"
    NOTES="$(raw_file "$NOTES_FILE" "$TAG")" || { echo "Error: tag $TAG exists, but has no $NOTES_FILE" >&2; exit 1; }
fi

# 4. The version file must be set to this version, as the package gets its version from it.
FILE_VERSION="$(raw_file "$VERSION_FILE" "$REF" | sed -n 's/^__version__ *= *["'"'"']\(.*\)["'"'"'].*/\1/p')"
if [[ "$FILE_VERSION" != "$VERSION" ]]; then
    echo "Error: $VERSION_FILE in $REPO ($REF) has version '$FILE_VERSION', not '$VERSION'." >&2
    echo "       Set it, commit and push first." >&2
    exit 1
fi

# 5. The tests must have passed for this commit.
TESTS="$(gh run list --repo "$REPO" --workflow "$TESTS_WORKFLOW" --commit "$SRC_SHA" -L1 \
    --json status,conclusion -q '.[0] | if . == null then "not run" elif .status != "completed" then .status else .conclusion end')"
[[ -n "$TESTS" ]] || TESTS="not run"
if [[ "$TESTS" != "success" && "${SKIP_TESTS:-}" != "1" ]]; then
    echo "Error: the tests ($TESTS_WORKFLOW) for ${SRC_SHA:0:8} are: $TESTS" >&2
    echo "       Wait for them or fix them, or set SKIP_TESTS=1." >&2
    exit 1
fi

# 6. Warn if the local clone has work that is not part of the release.
LOCAL_NOTE=""
if git -C "$REPO_ROOT" rev-parse HEAD >/dev/null 2>&1; then
    [[ "$(git -C "$REPO_ROOT" rev-parse HEAD)" == "$SRC_SHA" ]] || LOCAL_NOTE="local HEAD differs from the commit to release"
    [[ -z "$(git -C "$REPO_ROOT" status --porcelain)" ]] || LOCAL_NOTE="${LOCAL_NOTE:+$LOCAL_NOTE; }uncommitted local changes"
fi

# The text of the release: the notes without their title, and with links that work outside of the repo.
BODY="$(printf '%s\n' "$NOTES" | sed '1{/^# /d;}' | sed '/./,$!d' \
    | sed "s#](\.\./#](https://github.com/$REPO/blob/$TAG/#g")"

# --- plan ---

echo "Release plan for $PACKAGE $TAG"
echo "  repo         : $REPO ($DEFAULT_BRANCH @ ${SRC_SHA:0:8})"
echo "  version file : $VERSION ($VERSION_FILE)"
echo "  release notes: present ($NOTES_FILE)"
echo "  tests        : $TESTS"
echo "  pre-release  : $PRERELEASE"
echo "  workflow     : $PUBLISH_WORKFLOW uploads to https://pypi.org/project/$PACKAGE/$VERSION/"
if $TAG_EXISTS; then
    echo "  tag $TAG : already exists at ${SRC_SHA:0:8} (reused; the release uses this commit)"
else
    echo "  tag $TAG : will be created at $REPO@${SRC_SHA:0:8}"
fi
[[ -z "$LOCAL_NOTE" ]] || echo "  note         : $LOCAL_NOTE (only what is on GitHub is released)"

if [[ "${DRY_RUN:-}" == "1" ]]; then
    echo ""
    echo "[dry-run] all checks passed; no changes made."
    exit 0
fi

if [[ "${YES:-}" != "1" ]]; then
    echo "An upload to PyPI cannot be undone, and a version can be uploaded only once."
    read -r -p "Proceed with release? [y/N] " ans || ans=""
    [[ "$ans" =~ ^[Yy]$ ]] || { echo "Aborted."; exit 1; }
fi

# --- act ---

if ! $TAG_EXISTS; then
    echo "Creating tag $TAG in $REPO at ${SRC_SHA:0:8} ..."
    gh api -X POST "repos/$REPO/git/refs" \
        -f ref="refs/tags/$TAG" \
        -f sha="$SRC_SHA" >/dev/null
fi

echo "Publishing release $TAG in $REPO, which starts $PUBLISH_WORKFLOW ..."
RELEASE_ARGS=(--repo "$REPO" --verify-tag --title "$PACKAGE $VERSION" --notes "$BODY")
$PRERELEASE && RELEASE_ARGS+=(--prerelease)
gh release create "$TAG" "${RELEASE_ARGS[@]}"

echo ""
echo "Published. Watch the upload:"
echo "  https://github.com/$REPO/actions/workflows/$PUBLISH_WORKFLOW"
echo "  gh run watch \$(gh run list --repo $REPO --workflow $PUBLISH_WORKFLOW -L1 --json databaseId -q '.[0].databaseId')"
echo ""
echo "When it finishes, the package will be at:"
echo "  https://pypi.org/project/$PACKAGE/$VERSION/"
