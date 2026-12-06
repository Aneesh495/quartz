#!/usr/bin/env bash
# Install a user-local LDC into .toolchain when the machine has no D compiler.
# The download is the upstream release tarball. System ldc2 and dmd win when
# they are already on PATH, so a packaged compiler is never overwritten.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DEST="$ROOT/.toolchain"
VER="1.41.0"

if command -v ldc2 >/dev/null 2>&1 && command -v dub >/dev/null 2>&1; then
  exit 0
fi
if command -v dmd >/dev/null 2>&1 && command -v dub >/dev/null 2>&1; then
  exit 0
fi
if [[ -x "$DEST/bin/ldc2" && -x "$DEST/bin/dub" ]]; then
  exit 0
fi

os="$(uname -s)"
arch="$(uname -m)"
asset=""
case "${os}-${arch}" in
  Darwin-arm64) asset="ldc2-${VER}-osx-arm64.tar.xz" ; expected_sha256="157267042f10b047210619314aa719b4f0bf887601e93b1c634aa1ecb3c546e4" ;;
  Darwin-x86_64) asset="ldc2-${VER}-osx-x86_64.tar.xz" ; expected_sha256="5bcff48b63c56a45dbaacdb0c5bddc8ea6be86d4a0c7b2c7c8318e047f721181" ;;
  Linux-x86_64) asset="ldc2-${VER}-linux-x86_64.tar.xz" ; expected_sha256="4a439457f0fe59e69d02fd6b57549fc3c87ad0f55ad9fb9e42507b6f8e327c8f" ;;
  Linux-aarch64|Linux-arm64) asset="ldc2-${VER}-linux-aarch64.tar.xz" ; expected_sha256="1c4b950a13d53379ed4f564366c27ec56d6261e21686880d70c7486b3e8c7ba8" ;;
  *)
    echo "Quartz does not know an LDC build for ${os} ${arch}." >&2
    echo "Install ldc2 or dmd, put dub on PATH, and rerun make." >&2
    exit 1
    ;;
esac

url="https://github.com/ldc-developers/ldc/releases/download/v${VER}/${asset}"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

echo "Fetching ${asset}"
curl -fL --retry 3 --retry-delay 2 "$url" -o "$tmp/ldc.tar.xz"
if command -v sha256sum >/dev/null 2>&1; then
  actual_sha256="$(sha256sum "$tmp/ldc.tar.xz")"
else
  actual_sha256="$(shasum -a 256 "$tmp/ldc.tar.xz")"
fi
if [[ "${actual_sha256%% *}" != "$expected_sha256" ]]; then
  echo "Checksum mismatch for ${asset}; refusing to extract the archive." >&2
  exit 1
fi
tar -xJf "$tmp/ldc.tar.xz" -C "$tmp"

prefix=""
for candidate in "$tmp"/ldc2-*; do
  if [[ -x "$candidate/bin/ldc2" ]]; then
    prefix="$candidate"
    break
  fi
done
if [[ -z "$prefix" ]]; then
  echo "The LDC archive did not contain bin/ldc2." >&2
  exit 1
fi

rm -rf "$DEST"
mkdir -p "$DEST"
cp -a "$prefix"/. "$DEST"/
echo "LDC ${VER} is installed in .toolchain"
