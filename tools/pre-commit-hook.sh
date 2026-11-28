#!/bin/sh
# Block any commit that contains challenge data or anything derived from it.
bad=$(git diff --cached --name-only --diff-filter=ACMR | grep -E '^(data|cache|outputs)/|\.(mgf|parquet|npy|pkl)$|spectra_images' | grep -vE '^submission_files/')
if [ -n "$bad" ]; then
  echo "BLOCKED: these files are challenge data or derived from it and must not be committed:"
  echo "$bad" | sed 's/^/  /'
  echo "Unstage them with: git restore --staged <file>"
  exit 1
fi
# Notebooks with saved outputs leak data too.
for nb in $(git diff --cached --name-only --diff-filter=ACMR | grep '\.ipynb$'); do
  if grep -q '"outputs": \[[^]]' "$nb"; then
    echo "BLOCKED: $nb has saved outputs. Clear outputs before committing."; exit 1
  fi
done
exit 0
