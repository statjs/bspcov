#!/usr/bin/env bash
set -euo pipefail

# Ignore rolling tags and prereleases, even if they point at the same commit.
stable='^v(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)$'
previous=
tags=$(git tag --merged HEAD --sort=-version:refname --list 'v*')
while read -r candidate; do
  if [[ $candidate =~ $stable && $candidate != "$1" ]]; then
    previous=$candidate
    break
  fi
done <<< "$tags"

tag=$1
if [[ $tag == dev-latest ]]; then
  [[ -n $previous ]] || { echo "No stable ancestor found" >&2; exit 1; }
  count=$(git rev-list --count "$previous..HEAD")
  version="${previous#v}.$((9000 + count))"
  sed -i.bak -e "s/^Version: .*/Version: $version/" \
    -e "s/^Date: .*/Date: $(git show -s --format=%cs HEAD)/" DESCRIPTION
  mv DESCRIPTION.bak "$RUNNER_TEMP/original-DESCRIPTION"
else
  [[ $tag =~ $stable ]] || { echo "Expected vMAJOR.MINOR.PATCH" >&2; exit 1; }
  version=${tag#v}
  [[ $(git rev-parse "$tag^{commit}") == "$(git rev-parse HEAD)" ]]
  grep -Fxq "Version: $version" DESCRIPTION || {
    echo "DESCRIPTION version must match $tag" >&2
    exit 1
  }
fi

notes="$RUNNER_TEMP/notes.md"
if [[ -n $previous ]]; then
  echo "## Changes since $previous" > "$notes"
  range="$previous..HEAD"
else
  echo "## Initial release" > "$notes"
  range=HEAD
fi
{
  echo
  git log --no-merges --format='- %s (%h)' "$range"
  printf '\nBuilt from %s.\n' "$(git rev-parse HEAD)"
} >> "$notes"
printf 'VERSION=%s\nRELEASE_TAG=%s\n' "$version" "$tag" >> "$GITHUB_ENV"
