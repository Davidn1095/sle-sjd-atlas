#!/bin/bash
# Publish a built viewer archive to the gh-pages branch of the public repository: one commit with no parents, with a
# .nojekyll file, replacing the branch's previous commit (force push), so the data never accumulates in the history.
# Usage: bash viewer/publish_pages.sh <atlas_viewer_site.tar.gz> [remote]
#   remote: default https://github.com/Davidn1095/sle-sjd-atlas.git; the commit uses the GitHub no-reply identity.
set -euo pipefail
ARCHIVE=$(realpath "$1")
REMOTE=${2:-https://github.com/Davidn1095/sle-sjd-atlas.git}
NAME="David Nunez"
EMAIL="141753394+Davidn1095@users.noreply.github.com"
SUM=$(sha256sum "$ARCHIVE" | cut -c1-12)
W=$(mktemp -d "${TMPDIR:-/tmp}/pages_XXXXXX")
trap 'rm -rf "$W"' EXIT
tar -xzf "$ARCHIVE" -C "$W"
cd "$W/atlas_viewer"
touch .nojekyll
git init -q -b gh-pages
git add -A
git -c user.name="$NAME" -c user.email="$EMAIL" commit -q -m "Viewer site, built archive sha256 $SUM"
echo "commit $(git rev-parse --short HEAD): $(git ls-files | wc -l) files, no parents"
git push --force "$REMOTE" gh-pages
