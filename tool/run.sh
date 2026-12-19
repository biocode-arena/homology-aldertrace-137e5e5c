#!/bin/sh
set -eu
here=$(dirname "$0")
if [ ! -x "$here/alder" ]; then "$here/build.sh"; fi
exec "$here/alder" "$@"
