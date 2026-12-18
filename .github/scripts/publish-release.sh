#!/usr/bin/env bash
set -euo pipefail

archive="bspcov_$VERSION.tar.gz"
[[ -s $archive && -s bspcov-manual.pdf && -s $RUNNER_TEMP/notes.md ]]
args=(--title "bspcov $VERSION" --notes-file "$RUNNER_TEMP/notes.md")
if [[ $RELEASE_TAG != dev-latest ]]; then
  [[ $GITHUB_REF == "refs/tags/$RELEASE_TAG" ]]
  gh release create "$RELEASE_TAG" --verify-tag "${args[@]}" bspcov-manual.pdf "$archive"
  exit 0
fi

[[ $GITHUB_REF == refs/heads/main ]]
current=$(gh api "repos/$GITHUB_REPOSITORY/commits/main" --jq .sha)
if [[ $current != "$GITHUB_SHA" ]]; then
  echo "Skipping superseded build $GITHUB_SHA"
  exit 0
fi

# Upload both artifacts before replacing the previous development release.
draft="dev-build-$GITHUB_RUN_ID-$GITHUB_RUN_ATTEMPT"
gh release create "$draft" --draft --prerelease --target "$GITHUB_SHA" \
  "${args[@]}" bspcov-manual.pdf "$archive"
git tag -f dev-latest "$GITHUB_SHA"
git push --force origin refs/tags/dev-latest
if gh release view dev-latest >/dev/null 2>&1; then
  gh release delete dev-latest --yes
fi
gh release edit "$draft" --tag dev-latest --target "$GITHUB_SHA" \
  --draft=false --prerelease --latest=false
