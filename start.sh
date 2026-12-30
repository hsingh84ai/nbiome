#!/bin/sh
# Starts Nbiome on Linux or macOS: ./start.sh   (on macOS you can also double-click start.command)
# Uses the Node.js on this computer if it is 22.12 or later. Otherwise it downloads Node.js from nodejs.org into
# the folder .node/ next to this file, checks its SHA-256, and uses it from there. Nothing is installed system-wide;
# delete .node/ to remove it. start.mjs then installs the app's packages, builds the app and opens it.
set -e
cd "$(dirname "$0")"
NODE_VERSION=24.21.0
node_ok() { command -v node >/dev/null 2>&1 && node -e 'const [a, b] = process.versions.node.split(".").map(Number); process.exit(a > 22 || (a === 22 && b >= 12) ? 0 : 1)'; }

if ! node_ok; then
  case "$(uname -s)-$(uname -m)" in
    Linux-x86_64)              P=linux-x64;    SUM=6e1db87ef58b8819e5d5402eff1536491b18edd8eb7bee5ef7897876e88dc5ff ;;
    Linux-aarch64|Linux-arm64) P=linux-arm64;  SUM=724282c3b43aec998aa9527380465b45d229e021b58035f5f4f63095eabfe5d5 ;;
    Darwin-arm64)              P=darwin-arm64; SUM=bed7eea5325e1108f32ce5228ddd6a5f0f08a499ee42aa7442aea583702f6057 ;;
    Darwin-x86_64)             P=darwin-x64;   SUM=1462cb3b3046b815cf8ea436d3da450ec1a9f11dac7e5a46b0ada5305d7e8097 ;;
    *) echo "There is no Node.js download for this system ($(uname -s) $(uname -m)). Install Node.js 22.12 or later from https://nodejs.org and run this again."; exit 1 ;;
  esac
  D=".node/node-v$NODE_VERSION-$P"
  if [ ! -x "$D/bin/node" ]; then
    F="node-v$NODE_VERSION-$P.tar.gz"
    echo "Node.js 22.12 or later was not found. Downloading Node.js $NODE_VERSION into .node/ (this folder only)"
    mkdir -p .node
    if command -v curl >/dev/null 2>&1; then curl -fL --proto '=https' -o ".node/$F" "https://nodejs.org/dist/v$NODE_VERSION/$F"
    else wget -O ".node/$F" "https://nodejs.org/dist/v$NODE_VERSION/$F"; fi
    if command -v sha256sum >/dev/null 2>&1; then GOT=$(sha256sum ".node/$F" | cut -d' ' -f1); else GOT=$(shasum -a 256 ".node/$F" | cut -d' ' -f1); fi
    if [ "$GOT" != "$SUM" ]; then rm -f ".node/$F"; echo "The downloaded file does not have the expected SHA-256. It was deleted and nothing was started."; exit 1; fi
    tar -xzf ".node/$F" -C .node
    rm -f ".node/$F"
  fi
  PATH="$PWD/$D/bin:$PATH"; export PATH
fi
exec node start.mjs
