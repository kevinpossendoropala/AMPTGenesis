#!/usr/bin/env bash
# Install ROOT for the CI jobs: the official binary for Ubuntu 24.04 (the same version as
# on Delta, 6.32.02), checked against its SHA-256, and the system packages it links to.
#
#   ci/install-root.sh [prefix]          default prefix: /opt/root
#
# Writes ROOTSYS, PATH, LD_LIBRARY_PATH and CMAKE_PREFIX_PATH to $GITHUB_ENV when it is set
# (so that the following steps of a GitHub job see ROOT), otherwise prints them.
set -euo pipefail

VERSION=6.32.02
ARCHIVE=root_v$VERSION.Linux-ubuntu24.04-x86_64-gcc13.2.tar.gz
SHA256=cffeb578559491c34f1f4e7eddbeba773c2dfbe6906c8806fcdb71189da74665
PREFIX=${1:-/opt/root}

# Libraries the binary needs at run time, and the development files ROOT's CMake
# configuration asks for (nlohmann_json for ROOT::Eve, Vdt).
sudo apt-get install -y --no-install-recommends \
  libglew2.2 libftgl2 libgl2ps1.4 libglu1-mesa libopengl0 libglx0 libtbb12 libxxhash0 \
  libx11-6 libxpm4 libxft2 libxext6 libfreetype6 libpcre2-8-0 libsqlite3-0 \
  nlohmann-json3-dev libvdt-dev

tmp=$(mktemp -d)
curl -fsSL --retry 3 -o "$tmp/$ARCHIVE" "https://root.cern/download/$ARCHIVE"
echo "$SHA256  $tmp/$ARCHIVE" | sha256sum -c - >/dev/null
sudo mkdir -p "$PREFIX"
sudo tar -xzf "$tmp/$ARCHIVE" -C "$PREFIX" --strip-components=1
rm -rf "$tmp"

vars="ROOTSYS=$PREFIX
PATH=$PREFIX/bin:$PATH
LD_LIBRARY_PATH=$PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
CMAKE_PREFIX_PATH=$PREFIX${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
if [ -n "${GITHUB_ENV:-}" ]; then
  echo "$vars" >> "$GITHUB_ENV"
else
  echo "$vars"
fi
"$PREFIX/bin/root-config" --version
