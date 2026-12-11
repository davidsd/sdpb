#!/usr/bin/env python3
"""Checks the lists of installed headers, without building:

    dev/check_installed_headers.py [<source tree>]

The headers installed with libsdpb are listed twice: in the CMake build
(sdpb_installed_headers in src/sdpb/<dir>/CMakeLists.txt) and in the waf build
(installed_headers in wscript). Checks that both lists are the same and
that every SDPB header that an installed header includes ("..." includes
looked up next to the file, then under src/; <...> includes under src/) is
installed too, and that none includes the generated sdpb/sdpb_version.hxx
or a program's header (apps/). Prints what isn't so; exit status 1 then.
After a change to the includes of an installed header, run it and add the
headers it names to both lists.
"""

import os
import re
import sys

INCLUDE = re.compile(r'^\s*#\s*include\s*"([^"]+)"', re.M)
ANGLE_INCLUDE = re.compile(r'^\s*#\s*include\s*<([^>]+)>', re.M)
CMAKE_LIST = re.compile(r"sdpb_installed_headers\(([^)]*)\)")
WAF_LIST = re.compile(r"installed_headers\s*=\s*\[([^\]]*)\]")


def resolve(header, name, exists, angle=False):
    """The path of `name` included from `header` (with <...> if `angle`), or
    None if it isn't an SDPB file (e.g. a dependency's header)."""
    candidates = [os.path.normpath(os.path.join("src", name))]
    if not angle:
        candidates.insert(0, os.path.normpath(
            os.path.join(os.path.dirname(header), name)))
    for path in candidates:
        if exists(path):
            return path
    return None


def missing_includes(installed, read, exists):
    """Messages for the SDPB headers that installed headers include but
    that aren't installed. `read(path)` is a file's text or None."""
    messages = []
    for header in sorted(installed):
        text = read(header)
        if text is None:
            continue
        includes = [(name, False) for name in INCLUDE.findall(text)] + \
            [(name, True) for name in ANGLE_INCLUDE.findall(text)]
        for name, angle in includes:
            path = resolve(header, name, exists, angle)
            if path is not None and path not in installed:
                messages.append(f"{header} includes {path}, which is not "
                                "in the installed-header lists")
            elif path is None and name == "sdpb/sdpb_version.hxx":
                messages.append(f"{header} includes the generated {name}, "
                                "which is not installed")
            elif path is None and exists(os.path.join("apps", name)):
                messages.append(f"{header} includes apps/{name}, a "
                                "program's header")
    return messages


def read_lists(root):
    """(CMake list, waf list) of installed headers under `root`, as paths
    from `root`; None for a list that the tree doesn't have."""
    cmake = None
    for directory, _, files in os.walk(os.path.join(root, "src", "sdpb")):
        if "CMakeLists.txt" not in files:
            continue
        with open(os.path.join(directory, "CMakeLists.txt")) as f:
            for block in CMAKE_LIST.findall(f.read()):
                cmake = cmake or set()
                base = os.path.relpath(directory, root)
                cmake.update(os.path.normpath(os.path.join(base, item))
                             for item in block.split())
    waf = None
    wscript = os.path.join(root, "wscript")
    if os.path.exists(wscript):
        with open(wscript) as f:
            match = WAF_LIST.search(f.read())
        if match:
            waf = set(re.findall(r"['\"]([^'\"]+)['\"]", match.group(1)))
    return cmake, waf


def check(root):
    cmake, waf = read_lists(root)
    if cmake is None or waf is None:
        return ["no installed-header list in "
                + ("the CMake files" if cmake is None else "wscript")]
    messages = [f"{path}: in the CMake list, not in wscript"
                for path in sorted(cmake - waf)]
    messages += [f"{path}: in wscript, not in the CMake list"
                 for path in sorted(waf - cmake)]
    installed = cmake | waf
    exists = lambda path: os.path.isfile(os.path.join(root, path))

    def read(path):
        if not exists(path):
            return None
        with open(os.path.join(root, path)) as f:
            return f.read()

    messages += [f"{path}: listed, but there is no such file"
                 for path in sorted(installed) if not exists(path)]
    return messages + missing_includes(installed, read, exists)


def main():
    if len(sys.argv) > 2 or sys.argv[1:2] in (["-h"], ["--help"]):
        sys.exit(__doc__)
    messages = check(sys.argv[1] if len(sys.argv) == 2 else ".")
    for message in messages:
        print(message)
    sys.exit(1 if messages else 0)


if __name__ == "__main__":
    main()
