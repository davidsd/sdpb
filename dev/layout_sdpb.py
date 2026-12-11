#!/usr/bin/env python3
"""Move SDPB's sources into the library/program layout, with one libsdpb.

    python3 dev/layout_sdpb.py <root>

- Library code moves from src/<dir>/ to src/sdpb/<dir>/ (LIBRARY below), so
  that it is included as "sdpb/<dir>/...", the same way inside SDPB and in
  installed headers. Other unknown directories under src/ are treated as
  library code too, with a warning.
- Programs move from src/<program>/ to apps/<program>/. src/pmp2sdp/ holds
  both: the sources of add_executable(pmp2sdp ...) in its CMakeLists.txt
  (with their headers of the same name, or their whole subdirectory) go to
  apps/pmp2sdp/.
- src/sdpb/z_normalization.hxx (used by the sdpb program and a unit test)
  goes to the library, src/sdpb/sdp_solve/.
- #include "..." lines are rewritten where the move breaks them. As in the
  compiler, a name is first looked up next to the including file, then
  under src/. A header that moved elsewhere is then included as
  "sdpb/<dir>/..." (library) or "<program>/..." (apps/ is an include root
  of programs and tests). #include <...> lines of SDPB's headers are
  rewritten the same way, looked up under src/ only. Other includes stay.
- The generated sdpb_version.hxx is included as "sdpb/sdpb_version.hxx",
  like the library's own headers, and generated as
  <build>/generated/sdpb/sdpb_version.hxx.
- Build files: the paths in wscript and in CMakeLists.txt follow the move;
  programs and tests get apps/ as an include directory; apps/CMakeLists.txt
  adds the programs. The six library parts (PARTS) become one static
  library: CMake target sdpb_lib, to which each directory adds its sources;
  waf object libraries linked into libsdpb (task generator sdpb_lib).
  Programs and tests link sdpb_lib.

The whole tree is converted at once, from its paths and the contents of
its files, so the script can be applied to every commit of an old branch
(see dev/rebase_layout.py). It then checks that every #include and every
source file of the build files that was found before is still found, and
prints what isn't. Running it again on its output changes nothing; it
is not meant for trees made after the layout commit, e.g. a new
directory under src/sdpb/ would move to apps/sdpb/.
"""

import os
import re
import sys

LIBRARY = ["sdpb_util", "pmp", "pmp2sdp", "pmp_read", "sdp_solve",
           "sdpa_solve", "gpu"]
PROGRAMS = ["sdpb", "pvm2sdp", "sdp2input", "outer_limits",
            "approx_objective", "pmp2functions", "spectrum", "pmp2sdp",
            "sdp_points"]
# CMake targets and waf task generators of the library parts
PARTS = ["sdpb_util", "pmp", "pmp2sdp_lib", "pmp_read", "sdp_solve",
         "sdpa_solve"]
# Parts of src/pmp2sdp/ that belong to the program, if its CMakeLists.txt
# doesn't say.
PMP2SDP_PROGRAM = ({"main.cxx"}, {"Pmp2sdp_Parameters"})
HEADER_SUFFIXES = (".hxx", ".hpp", ".h", ".hh", ".cuh", ".ipp", ".tpp",
                   ".inl")
CXX_SUFFIXES = set(HEADER_SUFFIXES) | {".cxx", ".cpp", ".cc", ".cu"}
INCLUDE = re.compile(r'^(\s*#\s*include\s*")([^"]+)(")', re.M)
ANGLE_INCLUDE = re.compile(r'^(\s*#\s*include\s*<)([^>]+)(>)', re.M)
GENERATED = ("sdpb_version.hxx", "sdpb/sdpb_version.hxx")
WARNINGS = []


def warn(message):
    WARNINGS.append(message)


# CMake commands: name(arguments), arguments with nested parentheses

def cmake_commands(text):
    """[(start, end, indent, name, args)]: start of the line, end after the
    closing parenthesis and its newline."""
    out = []
    for m in re.finditer(r"^([ \t]*)(\w+)[ \t]*\(", text, re.M):
        depth, k, quoted = 1, m.end(), False
        while k < len(text) and depth:
            c = text[k]
            if c == '"' and text[k - 1] != "\\":
                quoted = not quoted
            elif not quoted and c == "(":
                depth += 1
            elif not quoted and c == ")":
                depth -= 1
            elif not quoted and c == "#":
                k = text.find("\n", k)
                if k < 0:
                    k = len(text)
                continue
            k += 1
        end = k + 1 if text[k:k + 1] == "\n" else k
        out.append((m.start(), end, m.group(1), m.group(2),
                    text[m.end():k - 1]))
    return out


def cmake_tokens(args):
    """Argument tokens and the whitespace before each: [(space, token)]."""
    return re.findall(r"(\s*)(\S+)", args)


def join_tokens(tokens, tail=""):
    return "".join(space + token for space, token in tokens) + tail


SCOPES = {"PUBLIC", "PRIVATE", "INTERFACE"}


def convert_cmake_targets(text):
    """The six library parts become sdpb_lib."""
    out, pos = [], 0
    for start, end, indent, name, args in cmake_commands(text):
        tokens = cmake_tokens(args)
        if not tokens or start < pos:
            continue
        tail = args[len(join_tokens(tokens)):]
        first = tokens[0][1]
        new = None
        if name == "add_library" and first in PARTS:
            if len(tokens) > 1 and tokens[1][1] == "STATIC":
                new = (f"{indent}target_sources(sdpb_lib PRIVATE" +
                       join_tokens(tokens[2:], tail) + ")")
            else:
                warn(f"add_library({first} ...) without STATIC: left as is")
        elif name == "target_link_libraries" and first in PARTS:
            items = [t for t in tokens[1:] if t[1] not in PARTS and
                     t[1] not in ("sdpb_options", "${SDPB_DEPENDENCIES}")]
            # Drop scope keywords left without items
            kept = []
            for i, t in enumerate(items):
                following = items[i + 1][1] if i + 1 < len(items) else None
                if t[1] in SCOPES and (following is None or
                                       following in SCOPES):
                    continue
                kept.append(t)
            new = "" if not kept else (
                f"{indent}target_link_libraries(sdpb_lib" +
                join_tokens(kept, tail) + ")")
        elif (name.startswith("target_") or name in (
                "set_target_properties", "add_dependencies")) and \
                first in PARTS:
            new = (f"{indent}{name}(sdpb_lib" + join_tokens(tokens[1:], tail)
                   + ")")
        elif name == "target_link_libraries" and \
                any(t[1] in PARTS for t in tokens[1:]):
            kept, linked = [tokens[0]], False
            for space, token in tokens[1:]:
                if token in PARTS or token == "sdpb_lib":
                    if linked:
                        continue
                    token, linked = "sdpb_lib", True
                kept.append((space, token))
            new = f"{indent}{name}(" + join_tokens(kept, tail) + ")"
        if new is None:
            continue
        out.append(text[pos:start])
        if new:
            out.append(new + text[start:end][len(text[start:end].rstrip("\n")):])
        pos = end
    out.append(text[pos:])
    return "".join(out)


# Variables that name the project's root, in paths of build files
ROOT_VARIABLE = re.compile(r"^\$\{(?:PROJECT|CMAKE)_SOURCE_DIR\}/")


def cmake_sources(text):
    """Source files named in add_executable/add_library/target_sources:
    relative to the directory, or "/"-prefixed from the project's root."""
    for _, _, _, name, args in cmake_commands(text):
        if name in ("add_executable", "add_library", "target_sources"):
            for _, token in cmake_tokens(args):
                token = ROOT_VARIABLE.sub("/", token)
                if os.path.splitext(token)[1] in CXX_SUFFIXES and \
                        "$" not in token:
                    yield token


def pmp2sdp_program(cmake):
    """(files, directories) of src/pmp2sdp/ that belong to the program."""
    if cmake is None:
        return PMP2SDP_PROGRAM
    for _, _, _, name, args in cmake_commands(cmake):
        tokens = [t for _, t in cmake_tokens(args)]
        if name == "add_executable" and tokens and tokens[0] == "pmp2sdp":
            files, dirs = set(), set()
            for token in tokens[1:]:
                if os.path.splitext(token)[1] not in CXX_SUFFIXES:
                    continue
                if "/" in token:
                    dirs.add(token.split("/")[0])
                else:
                    files.add(token)
                    stem = os.path.splitext(token)[0]
                    files.update(stem + s for s in HEADER_SUFFIXES)
            return files, dirs
    return PMP2SDP_PROGRAM


class Layout:
    """The move of one tree: `paths` are all files of the tree; `pmp2sdp`
    is the text of its src/pmp2sdp/CMakeLists.txt, if any."""

    def __init__(self, paths, pmp2sdp=None):
        self.paths = set(paths)
        self.program_files, self.program_dirs = pmp2sdp_program(pmp2sdp)

    def key(self):
        return (frozenset(self.paths), frozenset(self.program_files),
                frozenset(self.program_dirs))

    def new_path(self, path):
        """Where a file at `path` (relative to the root) goes."""
        parts = path.split("/")
        if parts[0] != "src" or len(parts) < 3:
            return path
        top, rest = parts[1], "/".join(parts[2:])
        if top == "sdpb":
            if parts[2] in LIBRARY or rest == "":
                return path  # already moved, or the library's directory
            if rest == "z_normalization.hxx":
                return "src/sdpb/sdp_solve/z_normalization.hxx"
            return "apps/sdpb/" + rest
        if top == "pmp2sdp" and (
                rest in self.program_files or
                (len(parts) > 3 and parts[2] in self.program_dirs)):
            return "apps/pmp2sdp/" + rest
        if top in LIBRARY:
            return "src/sdpb/" + path[len("src/"):]
        if top in PROGRAMS:
            return "apps/" + path[len("src/"):]
        warn(f"src/{top}/: not a known library or program directory; "
             "moved to src/sdpb/ as library code")
        return "src/sdpb/" + path[len("src/"):]

    def rewrite_include(self, old_file, new_file, name):
        if name == "sdpb_version.hxx":
            return "sdpb/sdpb_version.hxx"  # generated, in the build dir
        target = os.path.normpath(os.path.join(os.path.dirname(old_file),
                                               name))
        if target in self.paths:
            # Next to the including file
            new_target = self.new_path(target)
            relative = os.path.relpath(new_target, os.path.dirname(new_file))
            if relative == os.path.normpath(name):
                return name
            if os.path.dirname(new_target) == os.path.dirname(new_file):
                return relative
            moved = include_root(new_target)
            return moved if moved is not None else relative
        if "src/" + name in self.paths:
            moved = include_root(self.new_path("src/" + name))
            return moved if moved is not None else name
        return name

    def rewrite_angle_include(self, name):
        if name == "sdpb_version.hxx":
            return "sdpb/sdpb_version.hxx"
        if "src/" + name in self.paths:
            moved = include_root(self.new_path("src/" + name))
            return moved if moved is not None else name
        return name

    def convert_cxx(self, old_file, new_file, text):
        text = INCLUDE.sub(
            lambda m: m.group(1) + self.rewrite_include(
                old_file, new_file, m.group(2)) + m.group(3), text)
        text = ANGLE_INCLUDE.sub(
            lambda m: m.group(1) + self.rewrite_angle_include(m.group(2))
            + m.group(3), text)
        # Comments that name the moved header
        return re.sub(r"(?<![\w/])sdpb/z_normalization\.hxx",
                      "sdpb/sdp_solve/z_normalization.hxx", text)

    def convert_wscript(self, text):
        def move_paths(m):
            words = re.split(r"(\s+)", m.group(2))
            return m.group(1) + "".join(
                self.new_path(w) if w.startswith("src/") else w
                for w in words) + m.group(1)

        text = re.sub(r"(['\"])(src/[^'\"]*)\1", move_paths, text)
        # In build/generated/, as in CMake builds: build/sdpb is the program
        text = re.sub(r"(target=['\"])sdpb_version\.hxx",
                      r"\1generated/sdpb/sdpb_version.hxx", text)
        text = text.replace("Generate build/sdpb_version.hxx",
                            "Generate build/generated/sdpb/sdpb_version.hxx")
        text = re.sub(r"(default_includes = \[.*)\bbld\.bldnode\]",
                      r"\1bld.bldnode.make_node('generated')]", text)
        text = convert_waf_parts(text)
        if "program_includes" in text:
            return text
        m = re.search(r"^(\s*)default_includes = .*\n", text, re.M)
        if not m:
            warn("wscript: no default_includes; programs don't get apps/ "
                 "as an include directory")
            return text
        text = (text[:m.end()] + m.group(1) +
                "program_includes = default_includes + ['apps']\n" +
                text[m.end():])
        # In bld.program(...) calls, default_includes -> program_includes
        out, pos = [], 0
        for start, end in python_calls(text, r"bld\.program\("):
            out.append(text[pos:start])
            out.append(re.sub(r"\bdefault_includes\b", "program_includes",
                              text[start:end]))
            pos = end
        out.append(text[pos:])
        return "".join(out)

    def convert_top_cmake(self, text):
        """The new top-level CMakeLists.txt and apps/CMakeLists.txt."""
        programs = []

        def move(m):
            indent, name = m.group(1), m.group(2)
            if name in PROGRAMS and name not in LIBRARY:
                programs.append(name)
                return (f"{indent}add_subdirectory(apps)\n"
                        if len(programs) == 1 else "")
            new = self.new_path(f"src/{name}/CMakeLists.txt")
            return f"{indent}add_subdirectory({os.path.dirname(new)})\n"

        # Other paths under src/ (sources, files to copy, comments), first:
        # "src/sdpb/" names the new library directory afterwards
        text = TOP_CMAKE_PATH.sub(
            lambda m: m.group(1) + self.new_path(m.group(2)), text)
        text = re.sub(r"^([ \t]*)add_subdirectory\(src/(\w+)\)\n", move,
                      text, flags=re.M)
        text = text.replace("${generated_dir}/sdpb_version.hxx",
                            "${generated_dir}/sdpb/sdpb_version.hxx")
        text = text.replace("# Settings for all SDPB targets, linked to "
                            "sdpb_util",
                            "# Settings for all SDPB targets, linked to "
                            "sdpb_lib")
        text = convert_cmake_targets(text)
        if "add_library(sdpb_lib" not in text:
            m = re.search(r"^add_subdirectory\(src/sdpb/", text, re.M)
            if m:
                text = (text[:m.start()] +
                        "# libsdpb: the library code under src/sdpb/; each "
                        "directory adds its sources\n"
                        "add_library(sdpb_lib STATIC)\n"
                        "target_link_libraries(sdpb_lib PUBLIC sdpb_options "
                        "${SDPB_DEPENDENCIES})\n\n" + text[m.start():])
            else:
                warn("CMakeLists.txt: no add_subdirectory(src/sdpb/...); "
                     "sdpb_lib not defined")
        if not programs:
            return text, None
        if "pmp2sdp" not in programs:
            programs.insert(0, "pmp2sdp")
        apps = ("# Programs. Their own headers are included from here, e.g.\n"
                "# \"outer_limits/Function.hxx\"; the library's as "
                "\"sdpb/...\".\n"
                "# src/ first, as in waf and the tests: apps/sdpb/ and "
                "src/sdpb/ share the\n"
                "# prefix \"sdpb/\".\n"
                "include_directories(${PROJECT_SOURCE_DIR}/src "
                "${CMAKE_CURRENT_SOURCE_DIR})\n\n" +
                "".join(f"add_subdirectory({p})\n" for p in programs))
        return text, apps

    def convert(self, path, text):
        """[(new path, new text)] for the file at `path`."""
        if path == "wscript":
            return [(path, self.convert_wscript(text))]
        if path == "CMakeLists.txt":
            top, apps = self.convert_top_cmake(text)
            return [(path, top)] + (
                [("apps/CMakeLists.txt", apps)] if apps is not None else [])
        if os.path.basename(path) == "CMakeLists.txt":
            text = ROOT_CMAKE_PATH.sub(
                lambda m: m.group(1) + self.new_path(m.group(2)), text)
        if path == "test/CMakeLists.txt":
            return [(path, convert_test_cmake(convert_cmake_targets(text)))]
        if path == "src/pmp2sdp/CMakeLists.txt":
            library, program = split_pmp2sdp_cmake(text)
            out = [(self.new_path(path), convert_cmake_targets(library))]
            if program is not None:
                out.append(("apps/pmp2sdp/CMakeLists.txt",
                            convert_cmake_targets(program)))
            return out
        new = self.new_path(path)
        if os.path.basename(path) == "CMakeLists.txt":
            return [(new, convert_cmake_targets(text))]
        if converts_content(path):
            return [(new, self.convert_cxx(path, new, text))]
        return [(new, text)]


# A path under src/<dir>/ from the project's root, in any CMakeLists.txt
ROOT_CMAKE_PATH = re.compile(
    r"(\$\{(?:PROJECT|CMAKE)_SOURCE_DIR\}/)(src/\w+/[^\s\"'();]*)")
# The same in the top-level CMakeLists.txt, where it may also be relative
TOP_CMAKE_PATH = re.compile(
    r"(^|[\s\"'(]|\$\{(?:PROJECT|CMAKE|CMAKE_CURRENT)_SOURCE_DIR\}/)"
    r"(src/\w+/[^\s\"'();]*)", re.M)


def include_root(path):
    """The name of `path` under its include root (src/ or apps/)."""
    for root in ("src/", "apps/"):
        if path.startswith(root):
            return path[len(root):]
    return None


def python_calls(text, pattern):
    """[(start, end)] of the calls whose head matches `pattern` (ending in
    the opening parenthesis)."""
    out, pos = [], 0
    for call in re.finditer(pattern, text):
        if call.start() < pos:
            continue
        depth, k = 0, call.end() - 1
        while k < len(text):
            depth += {"(": 1, ")": -1, "[": 1, "]": -1}.get(text[k], 0)
            k += 1
            if depth == 0:
                break
        out.append((call.start(), k))
        pos = k
    return out


def use_argument(call):
    """(start, end) of the value of use= in a call, or None."""
    m = re.search(r"\buse=", call)
    if not m:
        return None
    depth, k = 0, m.end()
    while k < len(call):
        c = call[k]
        if c in "([":
            depth += 1
        elif c in ")]":
            if depth == 0:
                break
            depth -= 1
        elif c == "," and depth == 0:
            break
        k += 1
    return m.end(), k


PART_LITERAL = "|".join(re.escape(p) for p in PARTS)


def remove_parts(use):
    """use= value without the library parts."""
    use = re.sub(rf"\s*['\"](?:{PART_LITERAL})['\"]\s*,?", "", use)
    use = re.sub(r",(\s*)\]", r"\1]", use)
    use = re.sub(r"\[\s*,\s*", "[", use)
    use = re.sub(r"\[[ \t]+", "[", use)
    return re.sub(r"\s*\+\s*\[\s*\]", "", use)


def convert_waf_parts(text):
    """bld.stlib(...) of the library parts -> bld.objects(...); programs
    and tests use sdpb_lib; libsdpb after the last part."""
    text = re.sub(r"# All binaries \(except for sdpb_util itself\) depend "
                  r"also on sdpb_util\n",
                  "# Programs and tests link libsdpb\n", text)
    text = re.sub(r"(use_packages = external_packages \+ \[)'sdpb_util'\]",
                  r"\1'sdpb_lib']", text)
    out, pos, last_part, indent = [], 0, None, ""
    for start, end in python_calls(text, r"bld\.(?:stlib|program|objects)\("):
        call = text[start:end]
        target = re.search(r"\btarget=['\"](\w+)['\"]", call)
        part = target is not None and target.group(1) in PARTS
        if part and call.startswith("bld.stlib("):
            call = "bld.objects(" + call[len("bld.stlib("):].replace(
                "\n", "\n  ")
        use = use_argument(call)
        if use is not None:
            value = remove_parts(call[use[0]:use[1]])
            if part:
                # use_packages now contains sdpb_lib, which contains the part
                value = re.sub(r"\buse_packages\b", "external_packages",
                               value)
                if value.strip() != "external_packages":
                    warn(f"wscript: library part {target.group(1)} keeps "
                         f"use={value.strip()}: check it by hand")
            call = call[:use[0]] + value + call[use[1]:]
        out.append(text[pos:start])
        if part:
            line = text.rfind("\n", 0, start) + 1
            indent = re.match(r"[ \t]*", text[line:]).group(0)
        out.append(call)
        pos = end
        if part:
            last_part = sum(len(s) for s in out)
    out.append(text[pos:])
    text = "".join(out)
    if "name='sdpb_lib'" in text:
        return text
    if last_part is None:
        warn("wscript: no library parts found; libsdpb not defined")
        return text
    if not re.search(r"^[ \t]*external_packages\s*=", text, re.M):
        warn("wscript: no external_packages; the library parts and libsdpb "
             "use it")
    parts = ", ".join(f"'{p}'" for p in PARTS)
    block = (f"\n\n{indent}# libsdpb: the library parts above, as one "
             "library\n"
             f"{indent}bld(features='cxx cxxstlib',\n"
             f"{indent}    target='sdpb',\n"
             f"{indent}    name='sdpb_lib',\n"
             f"{indent}    use=external_packages + [{parts}],\n"
             f"{indent}    install_path=None)")
    return text[:last_part] + block + text[last_part:]


def split_pmp2sdp_cmake(text):
    """src/pmp2sdp/CMakeLists.txt -> (library part, program part): the
    program part has the commands whose first argument is pmp2sdp."""
    library, program, pos = [], [], 0
    for start, end, _, _, args in cmake_commands(text):
        tokens = cmake_tokens(args)
        if tokens and tokens[0][1] == "pmp2sdp":
            library.append(text[pos:start])
            program.append(text[start:end])
            pos = end
    library.append(text[pos:])
    if not program:
        return text, None
    return "".join(library).rstrip("\n") + "\n", "".join(program)


TEST_INCLUDES = re.compile(
    r"^(target_include_directories\((?:unit|integration)_tests PRIVATE src)"
    r"\)", re.M)


def convert_test_cmake(text):
    # src/ before apps/, as for the programs
    return TEST_INCLUDES.sub(
        r'\1 "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/apps")', text)


def converts_content(path):
    """Whether the script may change the contents of the file at `path`;
    other files only move (see Layout.new_path)."""
    return path == "wscript" or os.path.basename(path) == "CMakeLists.txt" \
        or (os.path.splitext(path)[1] in CXX_SUFFIXES and
            path.split("/")[0] in ("src", "apps", "test"))


def convert_tree(files, paths):
    """files: {path: text} of the files whose contents may change (see
    converts_content); paths: all files of the tree. Returns the Layout and
    the converted {path: text}."""
    layout = Layout(paths, files.get("src/pmp2sdp/CMakeLists.txt"))
    out = {}
    for path, text in files.items():
        for new, new_text in layout.convert(path, text):
            if new in out and out[new] != new_text:
                warn(f"{new}: two files move here; kept the first")
                continue
            out[new] = new_text
    return layout, out


# Checks of the result

def include_roots(path, moved):
    """Include roots of a file, before (moved=False) or after the move."""
    top = path.split("/")[0]
    roots = ["src", "external"]
    if moved and top in ("apps", "test"):
        roots.append("apps")
    if top == "test":
        roots.append("test/src")
    return roots


def sdpb_angle_includes(text):
    """Names of #include <...> lines that look like SDPB's headers."""
    return [m.group(2) for m in ANGLE_INCLUDE.finditer(text)
            if m.group(2).split("/")[0] in LIBRARY + PROGRAMS + ["sdpb"]
            or m.group(2) in GENERATED]


def unresolved_includes(files, paths, moved):
    """{file: [include]} of quoted includes, and of #include <...> that look
    like SDPB's, that aren't found."""
    out = {}
    for path, text in files.items():
        if os.path.splitext(path)[1] not in CXX_SUFFIXES:
            continue
        names = [(m.group(2), False) for m in INCLUDE.finditer(text)] + \
            [(name, True) for name in sdpb_angle_includes(text)]
        for name, angle in names:
            if name in GENERATED or not angle and os.path.normpath(
                    os.path.join(os.path.dirname(path), name)) in paths:
                continue
            if not any(f"{root}/{name}" in paths
                       for root in include_roots(path, moved)):
                out.setdefault(path, []).append(name)
    return out


def missing_build_sources(files, paths):
    """Sources named in CMakeLists.txt files and wscript that don't exist."""
    out = set()
    for path, text in files.items():
        if os.path.basename(path) == "CMakeLists.txt":
            for name in cmake_sources(text):
                full = os.path.normpath(
                    name[1:] if name.startswith("/") else
                    os.path.join(os.path.dirname(path), name))
                if full not in paths:
                    out.add((path, full))
        elif path == "wscript":
            for m in re.finditer(r"(['\"])((?:src|apps|test)/[^'\"]*)\1",
                                 text):
                for word in m.group(2).split():
                    if os.path.splitext(word)[1] in CXX_SUFFIXES and \
                            "*" not in word and word not in paths:
                        out.add((path, word))
    return out


def check(layout, old_files, new_files, new_paths):
    """Problems the move made: includes and build-file sources that were
    found before and aren't now."""
    problems = []
    before = unresolved_includes(old_files, layout.paths, moved=False)
    after = unresolved_includes(new_files, new_paths, moved=True)
    counts = {}
    for path, names in before.items():
        new = layout.new_path(path)
        counts[new] = counts.get(new, 0) + len(names)
    for path, names in sorted(after.items()):
        if len(names) > counts.get(path, 0):
            problems.append(f"{path}: #include not found: "
                            + ", ".join(names))
    missing_before = {layout.new_path(full) for _, full in
                      missing_build_sources(old_files, layout.paths)}
    for build_file, full in sorted(missing_build_sources(new_files,
                                                         new_paths)):
        if full not in missing_before:
            problems.append(f"{build_file}: source not found: {full}")
    return problems


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = sys.argv[1]
    paths = []
    for top in ("src", "apps", "test", "external"):
        for dirpath, _, names in os.walk(os.path.join(root, top)):
            paths += [os.path.relpath(os.path.join(dirpath, name), root)
                      for name in names]
    paths += [name for name in ("wscript", "CMakeLists.txt")
              if os.path.isfile(os.path.join(root, name))]
    files, moves = {}, []
    for path in paths:
        if path.split("/")[0] not in ("src", "apps") and \
                not converts_content(path):
            continue  # stays
        data = open(os.path.join(root, path), "rb").read()
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError:
            text = None
        if converts_content(path) and text is not None:
            files[path] = text
        else:
            moves.append((path, data))
    layout, converted = convert_tree(files, paths)
    out = {path: text.encode("utf-8") for path, text in converted.items()}
    for path, data in moves:
        out.setdefault(layout.new_path(path), data)
    modes = {layout.new_path(path): os.stat(os.path.join(root, path)).st_mode
             for path in list(files) + [p for p, _ in moves]}
    # Remove the old files, then write the new tree
    for path in list(files) + [p for p, _ in moves]:
        os.remove(os.path.join(root, path))
    for path, content in out.items():
        full = os.path.join(root, path)
        os.makedirs(os.path.dirname(full) or ".", exist_ok=True)
        with open(full, "wb") as f:
            f.write(content)
        if path in modes:
            os.chmod(full, modes[path])
    for top in ("src", "apps"):
        for dirpath, _, _ in os.walk(os.path.join(root, top), topdown=False):
            if not os.listdir(dirpath):
                os.rmdir(dirpath)
    new_paths = (set(paths) - set(files) - {p for p, _ in moves}) | set(out)
    problems = check(layout, files, converted, new_paths)
    for message in list(dict.fromkeys(WARNINGS)) + problems:
        print(f"layout_sdpb.py: {message}", file=sys.stderr)
    sys.exit(2 if problems else 0)


if __name__ == "__main__":
    main()
