#!/bin/bash
# Move branches made before the namespace commit onto it.
#
# usage: dev/rebase_namespace.sh <namespace commit> <branch>...
#
# <namespace commit> is "Put SDPB into namespace Sdpb" on master: its tree
# is dev/namespace_sdpb.py applied to its parent P, plus the dev/ files it
# adds. Each <branch> is a local branch that contains P (rebase it onto P
# first, as for any update from master) and not the namespace commit. Run
# this from a checkout of master; the branches must not be checked out in
# another worktree.
#
# Every commit of the branch made on top of P is replaced by a commit with
# the same author, date and message, whose tree is the script applied to
# the original commit's tree; P is replaced by the namespace commit. Each
# tree is computed on its own, so nothing can conflict. Commits that don't
# contain P (before a merge of P into the branch) stay as they are. Give
# all branches of a stack in one call: a commit they share is rewritten
# once, so each branch stays on top of the one below it.
#
# Afterwards, bring in the commits after the namespace commit as usual:
# - a branch with linear history: git rebase --update-refs master <top of
#   the stack>, then push --force-with-lease;
# - a branch that has merged master: git merge master, then push. A rebase
#   would replay its commits from before that merge onto converted code.
# Files the script can't put into the namespace are listed at the end
# (exit status 2): convert them by hand in a new commit.
set -euo pipefail
shopt -s inherit_errexit

if [ $# -lt 2 ]; then
  sed -n '2,28p' "$0"
  exit 1
fi
cd "$(git rev-parse --show-toplevel)"
N=$(git rev-parse --verify "$1^{commit}")
OLD=$(git rev-parse --verify "$N^1")
shift
DEV_FILES=(dev/namespace_sdpb.py dev/rebase_namespace.sh)

current=$(git symbolic-ref -q HEAD || true)
checked_out=$(git worktree list --porcelain | sed -n 's/^branch //p')
declare -A tip
for b in "$@"; do
  ref=$(git rev-parse --symbolic-full-name "$b")
  case "$ref" in
    refs/heads/*) ;;
    *) echo "error: $b is not a local branch" >&2; exit 1 ;;
  esac
  if [ "$ref" != "$current" ] && grep -qxF "$ref" <<< "$checked_out"; then
    echo "error: $b is checked out in another worktree" >&2
    exit 1
  fi
  if [ "$ref" = "$current" ]; then
    if ! git diff-index --quiet HEAD --; then
      echo "error: $b is checked out here with local changes" >&2
      exit 1
    fi
    for f in "${DEV_FILES[@]}"; do
      if [ -e "$f" ] && ! git cat-file -e "HEAD:$f" 2>/dev/null; then
        echo "error: $b is checked out here with an untracked $f;" \
          "run this from a checkout of master instead" >&2
        exit 1
      fi
    done
  fi
  if ! git merge-base --is-ancestor "$OLD" "$ref"; then
    echo "error: $b doesn't contain $OLD; rebase it onto $OLD first" >&2
    exit 1
  fi
  if git merge-base --is-ancestor "$N" "$ref"; then
    echo "error: $b already contains $N" >&2
    exit 1
  fi
  tip[$ref]=$(git rev-parse "$ref")
done

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
script="$tmp/namespace_sdpb.py"
git show "$N:dev/namespace_sdpb.py" > "$script"

# The script converts each file on its own, so a file's conversion depends
# only on its path and contents: converted[<blob> <path>] is the converted
# blob. failed=() makes it set while empty, for ${#failed[@]} under set -u.
declare -A converted failed=() converted_blob_of

is_dev_file() {
  local f
  for f in "${DEV_FILES[@]}"; do
    [ "$1" != "$f" ] || return 0
  done
  return 1
}

# Sets tree to the tree of: the script applied to <commit>, plus the dev/
# files of the namespace commit.
converted_tree() {
  local i line info mode type blob path key
  local modes=() blobs=() paths=() misses=()
  while IFS= read -r -d '' line; do
    info=${line%%$'\t'*}
    path=${line#*$'\t'}
    read -r mode type blob <<< "$info"
    ! is_dev_file "$path" || continue
    if [ "$type" = blob ] && [ "$mode" != 120000 ]; then
      key="$blob $path"
      [ -n "${converted[$key]+x}" ] || misses+=("$key")
    fi
    modes+=("$mode") blobs+=("$blob") paths+=("$path")
  done < <(git ls-tree -r -z "$1")
  if [ ${#misses[@]} -gt 0 ]; then
    rm -rf "$tmp/root"
    converted_blob_of=()
    for key in "${misses[@]}"; do
      converted_blob_of[${key#* }]=${key%% *}
      path="$tmp/root/${key#* }"
      mkdir -p "${path%/*}"
      git cat-file blob "${key%% *}" > "$path"
    done
    if ! python3 -I "$script" "$tmp/root" 2> "$tmp/err"; then
      cat "$tmp/err" >&2
      echo "error: dev/namespace_sdpb.py failed on commit $1" >&2
      exit 1
    fi
    cat "$tmp/err" >&2
    # Remember each reported file by (blob, path), to list it at the end.
    while IFS= read -r line; do
      path=${line#"namespace_sdpb.py: $tmp/root/"}
      path=${path%%": not put into the namespace: "*}
      failed["${converted_blob_of[$path]} $path"]=${line##*": not put into the namespace: "}
    done < <(grep -F ": not put into the namespace: " "$tmp/err" || true)
    for key in "${misses[@]}"; do
      converted[$key]=$(git hash-object -w --no-filters -- \
        "$tmp/root/${key#* }")
    done
  fi
  rm -f "$tmp/index"
  for i in "${!paths[@]}"; do
    blob=${blobs[$i]}
    key="$blob ${paths[$i]}"
    [ -z "${converted[$key]+x}" ] || blob=${converted[$key]}
    printf '%s %s\t%s\0' "${modes[$i]}" "$blob" "${paths[$i]}"
  done | GIT_INDEX_FILE="$tmp/index" git update-index -z --add --index-info
  git ls-tree -z "$N" -- "${DEV_FILES[@]}" \
    | GIT_INDEX_FILE="$tmp/index" git update-index -z --add --index-info
  tree=$(GIT_INDEX_FILE="$tmp/index" git write-tree)
}

# The script must turn the parent into the namespace commit.
converted_tree "$OLD"
if [ "$tree" != "$(git rev-parse "$N^{tree}")" ]; then
  echo "error: dev/namespace_sdpb.py applied to $OLD does not give $N" >&2
  exit 1
fi

# The commits that contain OLD, parents first.
declare -A new
new[$OLD]=$N
commits=$(git rev-list --topo-order --reverse --ancestry-path \
  "^$OLD" "${tip[@]}")
total=$(wc -w <<< "$commits")
i=0
for c in $commits; do
  i=$((i + 1))
  echo "[$i/$total] $(git log -1 --format='%h %s' "$c")" >&2
  parents=()
  for p in $(git rev-parse "$c^@"); do
    parents+=(-p "${new[$p]:-$p}")
  done
  converted_tree "$c"
  encoding=$(git log -1 --format=%e "$c")
  new[$c]=$(
    export GIT_AUTHOR_NAME GIT_AUTHOR_EMAIL GIT_AUTHOR_DATE
    GIT_AUTHOR_NAME=$(git log -1 --format=%an "$c")
    GIT_AUTHOR_EMAIL=$(git log -1 --format=%ae "$c")
    GIT_AUTHOR_DATE=$(git log -1 --format=%ad --date=raw "$c")
    git cat-file commit "$c" | sed '1,/^$/d' \
      | git -c i18n.commitEncoding="${encoding:-UTF-8}" \
        commit-tree "$tree" "${parents[@]}"
  )
done

# The checked-out branch first, since its update can fail; then all the
# others at once, so that a stack is never left half moved.
if [ -n "$current" ] && [ -n "${tip[$current]+x}" ]; then
  git reset -q --keep "${new[${tip[$current]}]}"
fi
for ref in "${!tip[@]}"; do
  [ "$ref" = "$current" ] \
    || printf 'update %s %s %s\n' "$ref" "${new[${tip[$ref]}]}" "${tip[$ref]}"
done | git update-ref -m rebase_namespace.sh --stdin
for ref in "${!tip[@]}"; do
  old=${tip[$ref]}
  if [ "$(git rev-list --count "$OLD..$old")" \
    = "$(git rev-list --count --ancestry-path "$OLD..$old")" ]; then
    next="git rebase --update-refs master"
  else
    next="git merge master (it has merged master: don't rebase it)"
  fi
  echo "${ref#refs/heads/}: $old -> ${new[$old]}; next: $next"
done
# Files the script reported, as they are at the branches' tips.
status=0
for ref in "${!tip[@]}"; do
  while IFS= read -r -d '' line; do
    info=${line%%$'\t'*}
    path=${line#*$'\t'}
    read -r mode type blob <<< "$info"
    [ -n "${failed["$blob $path"]+x}" ] || continue
    if [ $status = 0 ]; then
      echo "warning: these files were not put into the namespace, only" \
        "their macros renamed; convert them by hand in a new commit:" >&2
      status=2
    fi
    echo "  ${ref#refs/heads/}: $path: ${failed["$blob $path"]}" >&2
  done < <(git ls-tree -r -z "${tip[$ref]}")
done
if [ $status = 0 ] && [ ${#failed[@]} -gt 0 ]; then
  echo "note: the files reported above are fine at the branches' tips" >&2
fi
exit $status
