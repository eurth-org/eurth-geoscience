#!/usr/bin/env bash
# Commit and push the changed files of a Map-Archive clone in parts of at most 0.9 GB (GitHub refuses a push over 2 GB).
#   tools/push_archive.sh CLONE BRANCH "commit message"
# Never forces: if the branch has moved meanwhile, the push is refused and the script stops.
set -euo pipefail
cd "$1"; BRANCH="$2"; MSG="$3"; LIMIT=$((900*1000*1000))
part=0; size=0; list=$(mktemp)
flush() {
  [ -s "$list" ] || return 0
  part=$((part+1)); git add -A --pathspec-from-file="$list"
  if ! git diff --cached --quiet; then git commit -q -m "$MSG (part $part)"; git push -q origin "HEAD:refs/heads/$BRANCH"; echo "part $part: $(wc -l < "$list") files, $((size/1000000)) MB"; fi
  : > "$list"; size=0
}
while IFS= read -r -d '' e; do
  f="${e:3}"; s=$(stat -c %s "$f" 2>/dev/null || echo 0)
  if [ $((size+s)) -gt "$LIMIT" ]; then flush; fi
  printf '%s\n' "$f" >> "$list"; size=$((size+s))
done < <(git status --porcelain -z --no-renames --untracked-files=all -- IGS IOAA Fill)
flush
[ "$part" -gt 0 ] || echo "nothing changed"
