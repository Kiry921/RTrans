#!/usr/bin/env bash
# Fix conda-forge quarto package layout: the wrapper shipped in $PREFIX/bin
# expects bundled helper binaries under $PREFIX/bin/tools/x86_64/, while conda
# installs them directly into $PREFIX/bin.
#
# Usage (once after creating the environment):
#   bash bin/postinstall-quarto-fix.sh /local/klimovKA/envs/rtrans
set -euo pipefail

ENV_PREFIX="${1:-${CONDA_PREFIX:-}}"
if [[ -z "$ENV_PREFIX" || ! -d "$ENV_PREFIX/bin" ]]; then
  echo "Usage: $0 <conda-env-prefix>" >&2
  exit 1
fi

ARCH_DIR="$(uname -m)"
[[ "$ARCH_DIR" == "aarch64" ]] || ARCH_DIR="x86_64"
TOOLS="$ENV_PREFIX/bin/tools/$ARCH_DIR"
mkdir -p "$TOOLS/dart-sass"
for tool in deno pandoc esbuild; do
  if [[ -x "$ENV_PREFIX/bin/$tool" ]]; then
    ln -sf "$ENV_PREFIX/bin/$tool" "$TOOLS/$tool"
  fi
done
if [[ -x "$ENV_PREFIX/bin/sass" ]]; then
  ln -sf "$ENV_PREFIX/bin/sass" "$TOOLS/dart-sass/sass"
fi
echo "Quarto helper symlinks created in $TOOLS"
