#!/usr/bin/env python3
"""Move branches made before the layout commit onto it.

usage: dev/rebase_layout.py <layout commit> <branch>...

<layout commit> is "Move the library to src/sdpb/ and programs to apps/" on
master: its tree is dev/layout_sdpb.py applied to its parent P, plus the
dev/ files it adds. Each <branch> is a local branch that contains P (for a
branch from before the namespace commit: dev/rebase_namespace.sh first,
then rebase onto P) and not the layout commit. Run this from a checkout of
master; the branches must not be checked out in another worktree.

Every commit of the branch made on top of P is replaced by a commit with
the same author, date and message, whose tree is the script applied to the
original commit's tree; P is replaced by the layout commit. Files move as
the script moves them, so the branch's new files land in the new layout,
its #include lines are rewritten, and the sources it adds to the build
files go into libsdpb. Each tree is computed on its own, so the
conversion can't conflict. Commits that don't contain P (before a merge of
P into the branch) stay as they are. Give all branches of a stack in one
call: a commit they share is rewritten once. A branch made on a master
later than P but without the layout commit also has master's commits after
P: they are rewritten too, as if they were the branch's.

Afterwards, bring in the commits after the layout commit as usual:
- a branch with linear history: git rebase --update-refs master <top of
  the stack>, then push --force-with-lease;
- a branch with merges (e.g. of master, or of another branch): git merge
  master, then push.
These conflict only where the branch and master's later commits change the
same lines. The rebase drops rewritten commits of master (their patches are
already upstream); a merge keeps them next to the originals.

At the end, problems at each branch tip are listed (exit status 2), to fix
by hand: the script's warnings; an #include or a source file of the build
files that was found before the conversion and isn't after; and, for the
installed-header lists of this checkout (dev/check_installed_headers.py),
listed headers of the layout commit that the branch deletes or moves, and
listed headers that include headers not in the lists: change both lists.
"""

import importlib.util
import os
import subprocess
import sys
import tempfile

SCRIPT = "dev/layout_sdpb.py"
DEV_FILES = (SCRIPT, "dev/rebase_layout.py")


def git(*args, input=None, env=None):
    result = subprocess.run(["git", *args], input=input, env=env,
                            capture_output=True, check=False)
    if result.returncode != 0:
        sys.exit(f"error: git {' '.join(args)}: "
                 f"{result.stderr.decode(errors='replace').strip()}")
    return result.stdout


def rev(name):
    return git("rev-parse", "--verify", name).decode().strip()


def is_ancestor(a, b):
    return subprocess.run(["git", "merge-base", "--is-ancestor", a, b],
                          capture_output=True).returncode == 0


class Blobs:
    """Reads blobs with one `git cat-file --batch` process."""

    def __init__(self):
        self.proc = subprocess.Popen(["git", "cat-file", "--batch"],
                                     stdin=subprocess.PIPE,
                                     stdout=subprocess.PIPE)

    def read(self, sha):
        self.proc.stdin.write(sha.encode() + b"\n")
        self.proc.stdin.flush()
        header = self.proc.stdout.readline().split()
        size = int(header[2])
        data = self.proc.stdout.read(size)
        self.proc.stdout.read(1)
        return data


def ls_tree(commit):
    """[(mode, type, sha, path)] of all files of `commit`."""
    out = []
    for entry in git("ls-tree", "-r", "-z", commit).split(b"\0"):
        if not entry:
            continue
        info, path = entry.split(b"\t", 1)
        mode, kind, sha = info.decode().split()
        out.append((mode, kind, sha, path.decode()))
    return out


def load_script(commit, tmp):
    path = os.path.join(tmp, "layout_sdpb.py")
    with open(path, "wb") as f:
        f.write(git("show", f"{commit}:{SCRIPT}"))
    spec = importlib.util.spec_from_file_location("layout_sdpb", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_header_check():
    """dev/check_installed_headers.py of this checkout and its installed
    headers, or (None, None) if it has none."""
    path = "dev/check_installed_headers.py"
    if not os.path.exists(path):
        return None, None
    spec = importlib.util.spec_from_file_location("check_installed_headers",
                                                  path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    cmake, waf = module.read_lists(".")
    if cmake is None and waf is None:
        return None, None
    return module, (cmake or set()) | (waf or set())


class Converter:
    def __init__(self, script, blobs, layout_commit, index):
        self.script, self.blobs, self.index = script, blobs, index
        self.texts = {}  # sha -> text, or None if not UTF-8
        # (sha, path, layout key) -> ([(path, text)], the script's warnings)
        self.cache = {}
        self.shas = {}  # text -> sha of the blob written for it
        layout_files = ls_tree(layout_commit)
        self.dev = [e for e in layout_files if e[3] in DEV_FILES]
        # Installed headers that master adds later aren't on the branch yet
        self.layout_paths = {e[3] for e in layout_files}
        self.header_check, self.installed_headers = None, set()

    def text(self, sha):
        if sha not in self.texts:
            try:
                self.texts[sha] = self.blobs.read(sha).decode("utf-8")
            except UnicodeDecodeError:
                self.texts[sha] = None
        return self.texts[sha]

    def blob(self, text):
        if text not in self.shas:
            self.shas[text] = git("hash-object", "-w", "--stdin",
                                  input=text.encode("utf-8")).decode().strip()
        return self.shas[text]

    def convert(self, commit):
        """The Layout of `commit`, its files whose contents may change
        {path: text}, all its paths, and the converted entries
        {path: (mode, sha, text or None)}."""
        tree = [e for e in ls_tree(commit) if e[3] not in DEV_FILES]
        paths = [e[3] for e in tree]
        files = {}
        for mode, kind, sha, path in tree:
            if kind == "blob" and mode != "120000" and \
                    self.script.converts_content(path) and \
                    self.text(sha) is not None:
                files[path] = (sha, self.text(sha))
        pmp2sdp = files.get("src/pmp2sdp/CMakeLists.txt", (None, None))[1]
        layout = self.script.Layout(paths, pmp2sdp)
        key = layout.key()
        entries = {}
        for mode, kind, sha, path in tree:
            new_path = layout.new_path(path)
            if path in files:
                cache_key = (sha, path, key)
                if cache_key not in self.cache:
                    start = len(self.script.WARNINGS)
                    converted = layout.convert(path, files[path][1])
                    self.cache[cache_key] = (
                        converted, self.script.WARNINGS[start:])
                else:  # warn again, for problems()
                    self.script.WARNINGS.extend(self.cache[cache_key][1])
                outputs = [(p, sha if t == files[path][1] else self.blob(t),
                            t) for p, t in self.cache[cache_key][0]]
            else:
                outputs = [(new_path, sha, None)]
            for out_path, out_sha, text in outputs:
                out_mode = mode if out_path == new_path else "100644"
                if out_path in entries and entries[out_path][1] != out_sha:
                    print(f"warning: {commit[:12]}: two files move to "
                          f"{out_path}; kept the first", file=sys.stderr)
                    continue
                entries[out_path] = (out_mode, out_sha, text)
        return layout, {p: t for p, (_, t) in files.items()}, entries

    def tree(self, commit):
        """The tree of the script applied to `commit`, plus the dev files."""
        _, _, entries = self.convert(commit)
        for mode, _, sha, path in self.dev:
            entries[path] = (mode, sha, None)
        env = dict(os.environ, GIT_INDEX_FILE=self.index)
        if os.path.exists(self.index):
            os.remove(self.index)
        git("update-index", "-z", "--add", "--index-info", env=env,
            input=b"".join(f"{mode} {sha}\t{path}".encode() + b"\0"
                           for path, (mode, sha, _) in entries.items()))
        return git("write-tree", env=env).decode().strip()

    def problems(self, commit):
        """The script's warnings and check() of the converted `commit`."""
        del self.script.WARNINGS[:]
        layout, files, entries = self.convert(commit)
        new_files = {p: t for p, (_, _, t) in entries.items()
                     if t is not None}
        problems = self.script.check(layout, files, new_files, set(entries))
        if self.header_check is not None:
            problems += [f"{path}: an installed header that the branch "
                         "deletes or moves: change both lists"
                         for path in sorted(self.installed_headers)
                         if path in self.layout_paths and path not in entries]
            problems += self.header_check.missing_includes(
                self.installed_headers, new_files.get,
                lambda path: path in entries)
        return list(dict.fromkeys(self.script.WARNINGS)) + problems


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    os.chdir(git("rev-parse", "--show-toplevel").decode().strip())
    layout = rev(sys.argv[1] + "^{commit}")
    parent = rev(layout + "^1")

    current = subprocess.run(["git", "symbolic-ref", "-q", "HEAD"],
                             capture_output=True).stdout.decode().strip()
    checked_out = {line[len("branch "):] for line in git(
        "worktree", "list", "--porcelain").decode().splitlines()
        if line.startswith("branch ")}
    tips = {}
    for name in sys.argv[2:]:
        ref = git("rev-parse", "--symbolic-full-name", name).decode().strip()
        if not ref.startswith("refs/heads/"):
            sys.exit(f"error: {name} is not a local branch")
        if ref != current and ref in checked_out:
            sys.exit(f"error: {name} is checked out in another worktree")
        if ref == current:
            if subprocess.run(["git", "diff-index", "--quiet", "HEAD", "--"]
                              ).returncode != 0:
                sys.exit(f"error: {name} is checked out here with local "
                         "changes")
            sys.exit(f"error: {name} is checked out here; run this from a "
                     "checkout of master")
        if not is_ancestor(parent, ref):
            sys.exit(f"error: {name} doesn't contain {parent}; move it "
                     "there first (see the usage)")
        if is_ancestor(layout, ref):
            sys.exit(f"error: {name} already contains {layout}")
        tips[ref] = rev(ref)

    with tempfile.TemporaryDirectory() as tmp:
        script = load_script(layout, tmp)
        converter = Converter(script, Blobs(), layout,
                              os.path.join(tmp, "index"))
        converter.header_check, converter.installed_headers = \
            load_header_check()
        # The script must turn the parent into the layout commit.
        if converter.tree(parent) != rev(layout + "^{tree}"):
            sys.exit(f"error: {SCRIPT} applied to {parent} does not give "
                     f"{layout}")

        new = {parent: layout}
        commits = git("rev-list", "--topo-order", "--reverse",
                      "--ancestry-path", "^" + parent,
                      *tips.values()).decode().split()
        for i, commit in enumerate(commits, 1):
            subject = git("log", "-1", "--format=%h %s", commit).decode()
            print(f"[{i}/{len(commits)}] {subject.strip()}", file=sys.stderr)
            parents = []
            for p in git("rev-parse", commit + "^@").decode().split():
                parents += ["-p", new.get(p, p)]
            tree = converter.tree(commit)
            author = git("log", "-1", "--format=%an%x00%ae%x00%ad",
                         "--date=raw", commit).decode().split("\0")
            encoding = git("log", "-1", "--format=%e", commit).decode() \
                .strip() or "UTF-8"
            raw = git("cat-file", "commit", commit)
            message = raw[raw.index(b"\n\n") + 2:]
            env = dict(os.environ, GIT_AUTHOR_NAME=author[0],
                       GIT_AUTHOR_EMAIL=author[1],
                       GIT_AUTHOR_DATE=author[2].strip())
            new[commit] = git("-c", f"i18n.commitEncoding={encoding}",
                              "commit-tree", tree, *parents, input=message,
                              env=env).decode().strip()

        git("update-ref", "-m", "rebase_layout.py", "--stdin",
            input="".join(f"update {ref} {new[old]} {old}\n"
                          for ref, old in tips.items()).encode())
        for ref, old in tips.items():
            merges = git("rev-list", "--merges", "--count",
                         f"{parent}..{old}").strip() != b"0"
            step = ("git rebase --update-refs master" if not merges else
                    "git merge master (it has merges: don't rebase it)")
            print(f"{ref[len('refs/heads/'):]}: {old} -> {new[old]}; "
                  f"next: {step}")

        status = 0
        for ref, old in tips.items():
            for message in converter.problems(old):
                if status == 0:
                    print("warning: check these by hand:", file=sys.stderr)
                    status = 2
                print(f"  {ref[len('refs/heads/'):]}: {message}",
                      file=sys.stderr)
        sys.exit(status)


if __name__ == "__main__":
    main()
