#!/usr/bin/env python3
"""Put SDPB's C++ code into namespace Sdpb.

usage: python3 dev/namespace_sdpb.py [<repo root>]

For every C++ file under src/ and test/src/:
- code outside other libraries' namespaces (boost, std, El, ...) is wrapped
  in `namespace Sdpb { ... }`, after the file's leading #include block;
- existing top-level `namespace Sdpb::X` blocks become `namespace X`;
- main() stays global, after `using namespace Sdpb;`;
- `::name`, which meant SDPB's global `name`, becomes `Sdpb::name`;
- the macros that SDPB's headers define get the prefix SDPB_ (ASSERT ->
  SDPB_ASSERT), in code and comments, not in string literals.
Everywhere, namespace bodies lose their indentation
(.clang-format: NamespaceIndentation: None).

Each file is converted on its own, deterministically, and the conversion is
idempotent: running the script again changes nothing. Files it cannot
put into the namespace safely are reported, and only their macros are
renamed.

Branches made before the namespace commit are moved onto it with
dev/rebase_namespace.sh, which applies this script to each of their
commits, instead of by an ordinary rebase.
"""

import pathlib
import re
import sys

CXX_SUFFIXES = {".hxx", ".cxx", ".hpp", ".cpp", ".h", ".hh", ".cc", ".cu",
                ".cuh", ".ipp", ".tpp", ".inl"}
# Namespaces of other libraries: their blocks stay outside namespace Sdpb,
# and `::name` of them is not SDPB's.
FOREIGN = {"boost", "std", "El", "Catch", "rapidjson", "fmt", "nlohmann",
           "mpfr", "flint", "Eigen", "cub", "thrust", "cuda"}
NAMESPACE_HEAD = re.compile(r"^\s*(?:inline\s+)?namespace\s*([\w:]*)\s*$")
# `::name` of these stays global: C library functions that SDPB calls with
# a leading "::", and the global allocation functions (::operator new,
# ::new (p) T).
C_NAMES = {"getpid", "malloc_trim", "getenv", "sysconf", "gethostname",
           "mmap", "munmap", "open", "close", "read", "write", "exit",
           "abort", "signal", "raise", "sleep", "usleep", "time", "strlen",
           "memcpy", "memset", "fopen", "fclose", "getrusage", "stat",
           "operator", "new", "delete", "Sdpb"}
GLOBAL_QUALIFIED = re.compile(r"(?<![\w>)\]:])::([A-Za-z_]\w*)")
# Top-level `extern` declarations of these C library variables stay global:
# inside namespace Sdpb, `extern char **environ;` would declare
# Sdpb::environ, which nothing defines.
C_VARIABLES = {"environ", "__environ", "optarg", "optind", "opterr",
               "optopt", "timezone", "daylight", "tzname", "signgam",
               "program_invocation_name", "program_invocation_short_name"}
C_EXTERN = re.compile(r'^\s*extern\s+(?!")[^;(){}]*?\b(%s)\b[^;(){}]*;'
                      % "|".join(sorted(C_VARIABLES)))
# A namespace alias may stay global next to the #include it belongs to.
NAMESPACE_ALIAS = re.compile(
    r"^\s*namespace\s+\w+\s*=\s*[\w:]+\s*;\s*(//.*)?$")
# Macros defined in SDPB's headers (and not #undef'd there): installed
# headers would define them in user code, so they get the prefix SDPB_.
MACROS = {"THROW", "RUNTIME_ERROR", "LOGIC_ERROR", "ASSERT", "ASSERT_EQUAL",
          "DEBUG_STRING", "PRINT_WARNING", "VIRTUAL_NOT_IMPLEMENTED",
          "ABSTRACT_JSON_ARRAY_ELEMENT_PARSER",
          "ABSTRACT_JSON_OBJECT_ELEMENT_PARSER"}
RAW_PREFIXES = {"R", "u8R", "uR", "UR", "LR"}
IDENTIFIER = re.compile(r"[A-Za-z_]\w*")
NUMBER = re.compile(r"[0-9](?:[eEpP][+-]|[\w.'])*")

# Fixes for single files, applied after the conversion when the text is
# there: (path relative to the root, old text, new text).
FIXES = [
    # SDPB's malloc_trim() hides the C library's inside namespace Sdpb.
    ("src/sdpb_util/malloc_trim.hxx",
     "const bool success = malloc_trim(0);",
     "const bool success = ::malloc_trim(0);"),
    # Catch can't see Sdpb::operator<< for std::vector: print it here.
    ("test/src/unit_tests/cases/pmp_sampling.test.cxx",
     '        DYNAMIC_SECTION("poles=" << poles)\n',
     '        std::ostringstream poles_str;\n'
     '        poles_str << poles;\n'
     '        DYNAMIC_SECTION("poles=" << poles_str.str())\n'),
]
# Macros that must be used at global scope: they specialize templates of
# other libraries.
GLOBAL_MACRO = re.compile(
    r"^(BOOST_CLASS_|BOOST_SERIALIZATION_|BOOST_FUSION_ADAPT_"
    r"|CATCH_REGISTER_ENUM)\w*\(")
MAIN = re.compile(r"\bint\s+main\s*\(")


class ConversionError(Exception):
    pass


class Scan:
    """Braces, blocks, comments, literals and preprocessor lines of a file.

    Per line: brace depth and open namespace blocks at its start, whether it
    starts inside a literal or a block comment, whether it is a
    preprocessor line, its code spans (outside comments and literals).
    Top-level blocks: (kind, name, head line, open line, close line).
    """

    def __init__(self, lines):
        self.lines = lines
        n = len(lines)
        self.depth_at_start = [0] * n
        self.ns_stack_at_start = [None] * n
        self.in_literal_at_start = [False] * n  # raw or continued string
        self.in_comment_at_start = [False] * n
        self.is_preprocessor = [False] * n
        self.first_is_close = [False] * n  # first code char of line is '}'
        self.code_spans = [[] for _ in range(n)]
        self.top_blocks = []
        self._scan()
        self.top_namespaces = [(name, head, op, cl) for kind, name, head, op,
                               cl in self.top_blocks if kind == "ns"]

    def has_code(self, i):
        return any(self.lines[i][a:b].strip() for a, b in self.code_spans[i])

    def _scan(self):
        stack = []  # entries: dict(kind, name, head_line, open_line)
        state = "code"
        raw_end = None
        head = ""  # code since the last ';', '{' or '}'
        head_line = 0
        continuation = False
        for i, line in enumerate(self.lines):
            self.depth_at_start[i] = len(stack)
            self.ns_stack_at_start[i] = [e for e in stack if e["kind"] == "ns"]
            self.in_literal_at_start[i] = state in ("raw", "string")
            self.in_comment_at_start[i] = state == "block_comment"
            if continuation:
                self.is_preprocessor[i] = True
                continuation = line.rstrip("\r\n").endswith("\\")
                continue
            if state == "code" and line.lstrip().startswith("#"):
                self.is_preprocessor[i] = True
                continuation = line.rstrip("\r\n").endswith("\\")
                continue
            first_code_seen = False
            span_start = 0 if state == "code" else None
            j = 0
            while j < len(line):
                c = line[j]
                if state == "block_comment":
                    if line.startswith("*/", j):
                        state = "code"
                        j += 2
                        span_start = j
                        continue
                    j += 1
                    continue
                if state == "raw":
                    k = line.find(raw_end, j)
                    if k < 0:
                        break
                    state = "code"
                    j = k + len(raw_end)
                    span_start = j
                    continue
                if state in ("string", "char"):
                    quote = '"' if state == "string" else "'"
                    if c == "\\":
                        j += 2
                        continue
                    if c == quote:
                        state = "code"
                        span_start = j + 1
                    j += 1
                    continue
                # state == "code"
                if line.startswith("//", j):
                    self.code_spans[i].append((span_start, j))
                    span_start = None
                    break
                if line.startswith("/*", j):
                    self.code_spans[i].append((span_start, j))
                    span_start = None
                    state = "block_comment"
                    j += 2
                    continue
                m = re.match(r'(?:u8|[uUL])?R"([^()\\ ]{0,16})\(', line[j:])
                if m and (j == 0 or not (line[j - 1].isalnum()
                                         or line[j - 1] == "_")):
                    self.code_spans[i].append((span_start, j))
                    span_start = None
                    state = "raw"
                    raw_end = ")" + m.group(1) + '"'
                    j += m.end()
                    continue
                if c == '"':
                    self.code_spans[i].append((span_start, j))
                    span_start = None
                    state = "string"
                    j += 1
                    continue
                if c == "'":
                    # A digit separator (1'000) follows a number; a
                    # character literal may have a prefix (L'x', u8'x').
                    k = j
                    while k > 0 and (line[k - 1].isalnum()
                                     or line[k - 1] in "_.'"):
                        k -= 1
                    if k < j and line[k].isdigit():
                        j += 1
                        continue
                    self.code_spans[i].append((span_start, j))
                    span_start = None
                    state = "char"
                    j += 1
                    continue
                if not c.isspace() and not first_code_seen:
                    first_code_seen = True
                    self.first_is_close[i] = c == "}"
                if c == "{":
                    m = NAMESPACE_HEAD.match(head)
                    if m:
                        stack.append(dict(kind="ns", name=m.group(1),
                                          head_line=head_line, open_line=i))
                    else:
                        stack.append(dict(kind="other", name="",
                                          head_line=head_line, open_line=i))
                    head = ""
                elif c == "}":
                    if not stack:
                        raise ConversionError(f"line {i + 1}: unbalanced '}}'")
                    entry = stack.pop()
                    if not stack:
                        self.top_blocks.append(
                            (entry["kind"], entry["name"], entry["head_line"],
                             entry["open_line"], i))
                    head = ""
                elif c == ";":
                    head = ""
                else:
                    if not head.strip() and not c.isspace():
                        head_line = i
                    head += c
                j += 1
            if state == "code" and span_start is not None:
                self.code_spans[i].append((span_start, len(line)))
            if state in ("string", "char"):
                if state == "string" and line.rstrip("\r\n").endswith("\\"):
                    pass  # the string continues on the next line
                else:
                    state = "code"  # unterminated: an error in the source
            if state == "code":
                head += " "
        if stack:
            raise ConversionError("unbalanced braces")
        if state != "code":
            raise ConversionError(f"unterminated {state}")


def indent_of(line):
    return len(line) - len(line.lstrip(" "))


def remove_namespace_indentation(lines):
    """Remove the indentation that namespace blocks give their bodies.

    A block's indentation is the least indentation of its own lines of code
    (not comments, not lines of nested blocks), relative to the namespace
    line. Blocks that are not indented are left as they are.
    """
    scan = Scan(lines)
    amount = {}  # open_line -> how much the block indents its body

    def block_amount(entry):
        key = entry["open_line"]
        if key not in amount:
            base = indent_of(lines[entry["head_line"]])
            inner = scan.depth_at_start[key] + 1
            a = None
            for k in range(key + 1, len(lines)):
                if scan.depth_at_start[k] < inner:
                    break
                if scan.depth_at_start[k] > inner or scan.first_is_close[k] \
                        or scan.is_preprocessor[k] or not scan.has_code(k) \
                        or scan.in_literal_at_start[k] \
                        or scan.in_comment_at_start[k]:
                    continue
                d = max(0, indent_of(lines[k]) - base)
                a = d if a is None else min(a, d)
            amount[key] = a or 0
        return amount[key]

    out = []
    for i, line in enumerate(lines):
        if not line.strip() or scan.in_literal_at_start[i] or \
                scan.is_preprocessor[i]:
            out.append(line)
            continue
        stack = scan.ns_stack_at_start[i]
        if scan.first_is_close[i] and stack and \
                scan.depth_at_start[i] == \
                scan.depth_at_start[stack[-1]["open_line"]] + 1:
            stack = stack[:-1]  # the line closes the innermost namespace
        total = sum(block_amount(e) for e in stack)
        remove = min(total, indent_of(line))
        out.append(line[remove:])
    return out


def qualify_global_names(lines):
    """::name -> Sdpb::name for SDPB's names, in code only."""
    scan = Scan(lines)
    out = []
    for i, line in enumerate(lines):
        spans = scan.code_spans[i]
        if not spans or "::" not in line:
            out.append(line)
            continue
        pieces, pos = [], 0
        for a, b in spans:
            pieces.append(line[pos:a])
            pieces.append(GLOBAL_QUALIFIED.sub(
                lambda m: m.group(0) if m.group(1) in C_NAMES
                or m.group(1) in FOREIGN else "Sdpb::" + m.group(1),
                line[a:b]))
            pos = b
        pieces.append(line[pos:])
        out.append("".join(pieces))
    return out


def directive(line):
    return line.strip()[1:].strip()


def include_guard(lines, scan):
    """(#ifndef line, #endif line) of a whole-file include guard, or None."""
    pp = [i for i in range(len(lines)) if scan.is_preprocessor[i]]
    if len(pp) < 3:
        return None
    first, second = pp[0], pp[1]
    m = re.match(r"ifndef\s+(\w+)", directive(lines[first]))
    if not m or not re.match(r"define\s+%s\b" % m.group(1),
                             directive(lines[second])):
        return None
    for i in range(first):
        if scan.has_code(i):
            return None
    depth = 0
    for i in pp:
        d = directive(lines[i])
        if d.startswith("if"):
            depth += 1
        elif d.startswith("endif"):
            depth -= 1
            if depth == 0:
                if any(scan.has_code(k) for k in range(i + 1, len(lines))):
                    return None
                return first, i
    return None


def is_directive(lines, scan, i, skip):
    return scan.is_preprocessor[i] and i not in skip and \
        lines[i].lstrip().startswith("#")


def whole_file_if(lines, scan, skip, limit):
    """(#if line, #endif line) of a top-level #if ... #endif that has an
    #include, no #elif or #else of its own, and all the code of the file
    before `limit` (only #includes and comments outside it), or None."""
    i = 0
    while i < limit:
        if is_directive(lines, scan, i, skip) and \
                not scan.depth_at_start[i] and \
                directive(lines[i]).startswith("if"):
            depth, end, has_else, has_include = 0, None, False, False
            for k in range(i, limit):
                if not is_directive(lines, scan, k, skip):
                    continue
                d = directive(lines[k])
                if d.startswith("if"):
                    depth += 1
                elif d.startswith("endif"):
                    depth -= 1
                    if depth == 0:
                        end = k
                        break
                elif depth == 1 and d.startswith("el"):
                    has_else = True
                elif d.startswith("include"):
                    has_include = True
            if end is None:
                return None
            code_after = any(scan.has_code(k) and not scan.is_preprocessor[k]
                             for k in range(end + 1, limit))
            if not code_after:
                return (i, end) if has_include and not has_else else None
            if any(scan.has_code(k) and not scan.is_preprocessor[k]
                   for k in range(i, end)):
                return None  # code before the rest of the file
            i = end + 1
            continue
        if scan.has_code(i) and not scan.is_preprocessor[i]:
            return None
        i += 1
    return None


def if_ranges(lines, scan, skip):
    """Outermost top-level #if ... #endif ranges [start, end), except skip."""
    ranges, stack = [], []
    for i in range(len(lines)):
        if not scan.is_preprocessor[i] or scan.depth_at_start[i] or \
                i in skip:
            continue
        d = directive(lines[i])
        if d.startswith("if"):
            stack.append(i)
        elif d.startswith("endif") and stack:
            start = stack.pop()
            if not stack:
                ranges.append((start, i + 1))
    return ranges


def preamble_end(lines, scan, skip):
    """Index of the first line after the leading #include / #pragma block.

    The block ends at the last top-level #include (or #pragma once) before
    the first line of code; an #if around an #include extends it to the
    matching #endif, unless code comes first inside that #if.
    """
    end = 0
    if_stack = []
    for i, line in enumerate(lines):
        if scan.is_preprocessor[i]:
            if i in skip:
                continue
            d = directive(line)
            if d.startswith("if"):
                if_stack.append(i)
            elif d.startswith("endif") and if_stack:
                start = if_stack.pop()
                if end > start:
                    end = i + 1
            elif d.startswith("include") or d.startswith("pragma once"):
                end = i + 1
            continue
        if not scan.has_code(i):
            continue
        if if_stack and end > if_stack[0]:
            end = if_stack[0]  # code inside an #if: end before that #if
        break
    return end


def _last_nonblank(chunk):
    for k in range(len(chunk) - 1, -1, -1):
        if chunk[k].strip():
            return k
    return -1


def wrap(lines):
    scan = Scan(lines)
    guard = include_guard(lines, scan)
    skip = set(guard) if guard else set()
    limit = guard[1] if guard else len(lines)
    # A file inside `#ifdef SDPB_GPU ... #endif` is wrapped inside it.
    inner = whole_file_if(lines, scan, skip, limit)
    if inner:
        skip |= set(inner)
        limit = inner[1]
    start = preamble_end(lines, scan, skip)
    if inner:
        start = max(start, inner[0] + 1)

    # Top-level spans that stay outside namespace Sdpb.
    breaks = []  # (start, end, kind)
    converted = False
    for kind, name, head, open_line, close in scan.top_blocks:
        if head < start:
            continue
        if kind == "ns" and name == "Sdpb":
            converted = True
            breaks.append((head, close + 1, "sdpb"))
        elif kind == "ns" and name.split("::")[0] in FOREIGN:
            breaks.append((head, close + 1, "foreign"))
        elif kind == "other" and MAIN.search(
                "".join(lines[head:open_line + 1])):
            breaks.append((head, close + 1, "main"))
    for i in range(start, limit):
        if scan.depth_at_start[i]:
            continue
        if scan.is_preprocessor[i] and i not in skip and \
                directive(lines[i]).startswith("include"):
            breaks.append((i, i + 1, "include"))
        elif not scan.is_preprocessor[i] and GLOBAL_MACRO.match(lines[i]):
            parens, k = 0, i
            while k < limit:
                parens += lines[k].count("(") - lines[k].count(")")
                k += 1
                if parens <= 0:
                    break
            breaks.append((i, k, "macro"))
        elif not scan.is_preprocessor[i] and scan.has_code(i) and \
                C_EXTERN.match(lines[i]):
            breaks.append((i, i + 1, "c_extern"))
        elif not scan.is_preprocessor[i] and \
                re.match(r"^using namespace Sdpb;", lines[i]):
            converted = True
            breaks.append((i, i + 1, "sdpb"))
    # A break inside a top-level #if takes the whole #if ... #endif. Code
    # there that isn't a break itself would stay global: refuse it, except
    # namespace aliases.
    ranges = if_ranges(lines, scan, skip)
    in_break = set()
    for a, b, kind in breaks:
        if kind != "include":
            in_break.update(range(a, b))
    extended = []
    for a, b, kind in breaks:
        for ra, rb in ranges:
            if ra < b and a < rb:
                for k in range(ra, rb):
                    if scan.has_code(k) and not scan.is_preprocessor[k] \
                            and k not in in_break \
                            and not NAMESPACE_ALIAS.match(lines[k]):
                        what = {"include": "an #include", "main": "main()",
                                "c_extern": "an extern C variable"}.get(
                            kind, "code that stays global")
                        raise ConversionError(
                            f"line {k + 1}: code in the #if of line "
                            f"{ra + 1} would stay outside the namespace "
                            f"with {what} there; convert by hand")
                a, b = min(a, ra), max(b, rb)
        extended.append((a, b, kind))
    extended.sort()
    merged = []
    for a, b, kind in extended:
        if merged and a < merged[-1][1]:
            pa, pb, pkind = merged[-1]
            kind = "main" if "main" in (kind, pkind) else pkind
            merged[-1] = (pa, max(pb, b), kind)
        else:
            merged.append((a, b, kind))

    # Comments right above a break belong to it.
    moved = []
    prev_end = start
    for a, b, kind in merged:
        while a - 1 >= prev_end and lines[a - 1].strip() and \
                not scan.has_code(a - 1) and not scan.is_preprocessor[a - 1]:
            a -= 1
        moved.append((a, b, kind))
        prev_end = b

    segments = []  # (start, end, kind); kind "code" is wrapped
    pos = start
    for a, b, kind in moved:
        segments.append((pos, a, "code"))
        segments.append((a, b, kind))
        pos = b
    segments.append((pos, limit, "code"))
    segments = [s for s in segments if s[0] < s[1]]

    has_code = {s: any(scan.has_code(k) and not scan.is_preprocessor[k]
                       for k in range(s[0], s[1])) for s in segments}
    if converted:
        if any(kind == "code" and has_code[(a, b, kind)]
               for a, b, kind in segments):
            raise ConversionError("partly in namespace Sdpb already; "
                                  "convert it by hand")
        return lines

    renamed = list(lines)
    for name, head, _, _ in scan.top_namespaces:
        if name.startswith("Sdpb::") and head >= start:
            renamed[head] = re.sub(r"\bnamespace\s+Sdpb::", "namespace ",
                                   renamed[head], count=1)
    # Inside other libraries' namespaces, this file's own namespaces are
    # now in Sdpb.
    own = sorted({name.split("::")[0] for name, head, _, _ in
                  scan.top_namespaces if name and head >= start
                  and name.split("::")[0] not in FOREIGN} - {"Sdpb"})
    own_re = re.compile(r"(?<![\w:])(%s)::" % "|".join(own)) if own else None

    out = list(lines[:start])
    for a, b, kind in segments:
        chunk = renamed[a:b]
        if kind == "main":
            if out and out[-1].strip():
                out.append("\n")
            out.extend(["using namespace Sdpb;\n", "\n"])
            out.extend(chunk)
        elif kind in ("foreign", "macro") and own_re:
            out.extend(own_re.sub(r"Sdpb::\1::", line) for line in chunk)
        elif kind != "code" or not has_code[(a, b, kind)]:
            out.extend(chunk)
        else:
            first = 0
            while not chunk[first].strip():
                first += 1
            last = _last_nonblank(chunk)
            out.extend(chunk[:first])
            if out and out[-1].strip():
                out.append("\n")
            out.extend(["namespace Sdpb\n", "{\n"])
            out.extend(chunk[first:last + 1])
            out.append("}\n")
            out.extend(chunk[last + 1:])
    out.extend(lines[limit:])
    return out


def rename_macros(text):
    """MACROS -> SDPB_ + name, in code and comments, including preprocessor
    lines; string and character literals stay as they are."""
    out, i, n = [], 0, len(text)
    state = "code"  # code, line_comment, block_comment
    while i < n:
        c = text[i]
        if c.isascii() and (c.isalpha() or c == "_"):
            m = IDENTIFIER.match(text, i)
            word, j = m.group(0), m.end()
            if (state == "code" and word in RAW_PREFIXES
                    and text.startswith('"', j)):
                k = text.find("(", j)
                close = ")" + text[j + 1:k] + '"'
                e = text.find(close, k + 1) if k >= 0 else -1
                end = n if e < 0 else e + len(close)
                out.append(text[i:end])
                i = end
                continue
            inside_word = i > 0 and (text[i - 1].isalnum()
                                     or text[i - 1] == "_")
            out.append("SDPB_" + word
                       if word in MACROS and not inside_word else word)
            i = j
            continue
        if state == "line_comment":
            if c == "\n":
                state = "code"
        elif state == "block_comment":
            if text.startswith("*/", i):
                out.append("*/")
                i += 2
                state = "code"
                continue
        elif text.startswith("//", i):
            state = "line_comment"
        elif text.startswith("/*", i):
            out.append("/*")
            i += 2
            state = "block_comment"
            continue
        elif c in "\"'":
            # A string or character literal. It ends at its closing quote or,
            # if unterminated (an apostrophe in an #error line or in #if 0),
            # at the end of the line.
            j = i + 1
            while j < n and text[j] != c and text[j] != "\n":
                if text.startswith("\\\r\n", j):
                    j += 3
                else:
                    j += 2 if text[j] == "\\" else 1
            if j < n and text[j] == c:
                j += 1
            out.append(text[i:j])
            i = j
            continue
        elif c in "0123456789":
            # A number, with its digit separators (1'000).
            m = NUMBER.match(text, i)
            out.append(m.group(0))
            i = m.end()
            continue
        out.append(c)
        i += 1
    return "".join(out)


def keep_continuation_columns(old, new):
    """Where renaming made a line longer and it ends in a padded backslash
    (a macro definition), take the padding back, so that the backslash keeps
    its column when it can."""
    old_lines = old.splitlines(keepends=True)
    new_lines = new.splitlines(keepends=True)
    out = []
    for a, b in zip(old_lines, new_lines):
        m = re.search(r"( {2,})\\(\r?\n)$", b)
        if m and len(b) > len(a):
            cut = min(len(b) - len(a), len(m.group(1)) - 1)
            b = b[:m.start()] + " " * (len(m.group(1)) - cut) + b[m.end(1):]
        out.append(b)
    return "".join(out)


def convert(path):
    with open(path, encoding="utf-8", newline="") as f:
        text = f.read()
    lines = text.splitlines(keepends=True)
    if lines and not lines[-1].endswith("\n"):
        lines[-1] += "\n"
    try:
        lines = wrap(qualify_global_names(remove_namespace_indentation(lines)))
    except ConversionError as e:
        print(f"namespace_sdpb.py: {path}: not put into the namespace: {e}",
              file=sys.stderr)
    # The macros are renamed even in a file that couldn't be wrapped, since
    # their old names no longer exist.
    wrapped = "".join(lines)
    new = keep_continuation_columns(wrapped, rename_macros(wrapped))
    if new != text and new != text + "\n":
        with open(path, "w", encoding="utf-8", newline="") as f:
            f.write(new)


def replace_in_file(path, old, new):
    if not path.is_file():
        return
    with open(path, encoding="utf-8", newline="") as f:
        text = f.read()
    if old in text:
        with open(path, "w", encoding="utf-8", newline="") as f:
            f.write(text.replace(old, new))


def main():
    root = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else ".")
    replace_in_file(root / ".clang-format", "NamespaceIndentation: All",
                    "NamespaceIndentation: None")
    for top in (root / "src", root / "test" / "src"):
        for path in sorted(top.rglob("*")):
            if path.suffix in CXX_SUFFIXES and path.is_file():
                convert(path)
    for rel, old, new in FIXES:
        replace_in_file(root / rel, old, new)


if __name__ == "__main__":
    main()
