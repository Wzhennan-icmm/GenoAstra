#!/usr/bin/env bash
# From the repository root. Keep the original archive outside the output folders.
set -euo pipefail
commit=068a4b2497f61c866c4727bfbfd78b4361ba27c8
archive=Astral.5.7.8.zip
curl -fsSL --retry 4 "https://raw.githubusercontent.com/smirarab/ASTRAL/$commit/$archive" -o "$archive"
test "$(git hash-object "$archive")" = 3150e813e223dbc47dbf3d64829be048ef059e5d
unzip -oq "$archive" 'Astral/astral.5.7.8.jar' 'Astral/lib/*'
test -s Astral/astral.5.7.8.jar
sha256sum "$archive" Astral/astral.5.7.8.jar
