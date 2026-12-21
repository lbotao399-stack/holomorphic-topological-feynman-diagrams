#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
dest=$(realpath -m "${1:?new scratch directory}")
mkdir "$dest" # Fresh directory required; never overwrite a production tree.
(cd "$here"; sha256sum -c SHA256SUMS)
while read -r hash path; do
 case "$path" in
  ./part[123]_*)
   base=${path##*/}
   test ! -e "$dest/$base"
   cp "$here/$path" "$dest/$base"
   printf '%s  %s\n' "$hash" "$base" >> "$dest/SHA256SUMS"
   ;;
 esac
done < "$here/SHA256SUMS"
(cd "$dest"; sha256sum -c SHA256SUMS)
