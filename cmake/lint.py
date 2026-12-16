#!/usr/bin/env python3
"""Run clang-tidy and cppcheck on a C++ project, the way the cpp-analysis skill sets out.

Default: the files changed against HEAD (and untracked ones). A changed source file is checked as itself; a changed
header through the test units that include it, since a header is analysed only inside a translation unit. Only
findings in the changed files are reported (decision A6). --full checks every project unit and reports every
finding in the project (A8, A11); --analyzer adds clang-analyzer-*, before a release only (A14); with --cppcheck-only
it runs cppcheck alone, for the other presets of a project with compiler- or platform-specific branches (A12). --hook is the Claude Code Stop hook: findings go to stderr and
exit with 2, which keeps the agent working until they are fixed or suppressed (A2).

A compile command that defines LINT_SKIP is left out: a target built to fail, such as a test that a deprecation
warning stops the build, would otherwise report its expected error. Both tools then read a copy of the compile
database without those commands (<build>/lint-db).

Baseline from ~/.claude/skills/cpp-analysis/baseline; copy it to the project's cmake/ folder.
"""
import argparse
import concurrent.futures
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

CPPCHECK_MIN = (2, 22)  # the version the baseline was measured with; 2.14 lacks C++23 forms Numerixx uses
# functionStatic: a member that a concept or protocol calls on an object cannot be static, and cppcheck cannot tell
# such a member from one that could be.
CPPCHECK_ARGS = ["--enable=warning,performance,portability,style", "--std=c++23", "--inline-suppr", "--quiet",
                 "--suppress=functionStatic"]
SOURCE_EXT = {".cpp", ".cc", ".cxx"}
HEADER_EXT = {".hpp", ".h", ".hh", ".hxx", ".ipp"}
DIAG = re.compile(r"^(?P<file>.+?):(?P<line>\d+):(?P<col>\d+): (?P<sev>warning|error|style|performance|portability"
                  r"|information): (?P<msg>.*)$")
SKIP_DEFINE = re.compile(r'(?:^|\s|")[-/]DLINT_SKIP(?:[\s"=]|$)')
INCLUDE = re.compile(r'^\s*#\s*include\s*[<"]([^>"]+)[>"]', re.MULTILINE)


def norm(path):
    return os.path.normcase(os.path.abspath(path))


def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace", **kw)


def git(root, *args):
    return run(["git", "-C", str(root), *args]).stdout.splitlines()


def changed_files(root):
    names = git(root, "diff", "--name-only", "HEAD") + git(root, "ls-files", "--others", "--exclude-standard")
    paths = {norm(root / n) for n in names}
    return {p for p in paths if Path(p).suffix in SOURCE_EXT | HEADER_EXT and os.path.exists(p)}


def msvc_environment():
    """The environment of vcvars64.bat, for a compile database made by cl or clang-cl outside a developer shell."""
    vswhere = Path(os.environ.get("ProgramFiles(x86)", r"C:\Program Files (x86)")) / \
        "Microsoft Visual Studio/Installer/vswhere.exe"
    if not vswhere.exists():
        return None
    install = run([str(vswhere), "-latest", "-products", "*", "-property", "installationPath"]).stdout.strip()
    vcvars = Path(install) / "VC/Auxiliary/Build/vcvars64.bat"
    if not vcvars.exists():
        return None
    out = run(f'cmd /c ""{vcvars}" >nul && set"', shell=True).stdout
    return dict(line.split("=", 1) for line in out.splitlines() if "=" in line)


def needs_msvc(entries):
    args = entries[0].get("arguments")
    m = re.match(r'\s*(?:"([^"]+)"|(\S+))', entries[0].get("command", ""))
    first = args[0] if args else (m.group(1) or m.group(2)) if m else ""
    tool = Path(first).stem.lower()
    return tool in {"cl", "clang-cl"} and "INCLUDE" not in os.environ


def find_tool(name, given):
    """The tool from --<name>, else the environment variable (CLANG_TIDY, CPPCHECK), else PATH."""
    exe = given or os.environ.get(name.upper().replace("-", "_")) or shutil.which(name)
    if not exe:
        sys.exit(f"lint: {name} not found: put it on PATH, or set {name.upper().replace('-', '_')} to it")
    return exe


def find_cppcheck(given):
    exe = find_tool("cppcheck", given)
    m = re.search(r"(\d+)\.(\d+)", run([exe, "--version"]).stdout)
    if not m or (int(m.group(1)), int(m.group(2))) < CPPCHECK_MIN:
        sys.exit(f"lint: {exe} is not cppcheck {CPPCHECK_MIN[0]}.{CPPCHECK_MIN[1]} or later: put a newer one first "
                 f"on PATH, or set CPPCHECK to it")
    return exe


def include_graph(root, files):
    """Each project file -> the project files it includes, resolved by path suffix (enough for a project's own
    quoted and angled includes)."""
    by_suffix = {}
    for f in files:
        parts = Path(f).parts
        for i in range(len(parts)):
            by_suffix.setdefault(os.path.normcase(os.path.join(*parts[i:])), set()).add(f)
    graph = {}
    for f in files:
        text = Path(f).read_text(encoding="utf-8", errors="replace")
        graph[f] = set().union(*[by_suffix.get(os.path.normcase(os.path.normpath(inc)), set())
                                 for inc in INCLUDE.findall(text)] or [set()])
    return graph


def includes(graph, unit, header):
    seen, todo = set(), [unit]
    while todo:
        f = todo.pop()
        if f == header:
            return True
        if f not in seen:
            seen.add(f)
            todo.extend(graph.get(f, ()))
    return False


def select_units(root, units, changed, test_dir):
    """Changed sources that are units, plus the test units (else any units) that include a changed header."""
    picked, notes = {u for u in units if u in changed}, []
    headers = [c for c in changed if Path(c).suffix in HEADER_EXT]
    if headers:
        files = [norm(root / n) for n in git(root, "ls-files") + git(root, "ls-files", "--others",
                                                                         "--exclude-standard")
                 if Path(n).suffix in SOURCE_EXT | HEADER_EXT]
        graph = include_graph(root, [f for f in files if os.path.exists(f)])
        tests = norm(root / test_dir) + os.sep
        for h in headers:
            users = [u for u in units if includes(graph, u, h)]
            in_tests = [u for u in users if u.startswith(tests)]
            picked.update(in_tests or users)
            if not users:
                notes.append(f"lint: note: no unit includes {os.path.relpath(h, root)}; it was not checked")
    return picked, notes


def tidy(exe, db_dir, unit, analyzer, env, timeout):
    cmd = [exe, "-p", str(db_dir), "--quiet"] + (["--checks=clang-analyzer-*"] if analyzer else []) + [unit]
    try:
        return run(cmd, env=env, timeout=timeout).stdout
    except subprocess.TimeoutExpired:
        return f"lint: note: clang-tidy timed out after {timeout} s on {unit}"


def cppcheck(exe, build_dir, db_dir, units, env):
    cmd = [exe, f"--project={db_dir / 'compile_commands.json'}", *CPPCHECK_ARGS,
           f"--cppcheck-build-dir={build_dir / 'cppcheck'}", f"-j{os.cpu_count()}",
           "--template={file}:{line}:{column}: {severity}: {message} [{id}]"]
    cmd += [f"--file-filter={u}" for u in units]
    (build_dir / "cppcheck").mkdir(exist_ok=True)
    return run(cmd, env=env).stderr


def findings(text, keep):
    out = set()
    for line in text.splitlines():
        m = DIAG.match(line.strip())
        if m and keep(norm(m.group("file"))):
            out.add(f"{norm(m.group('file'))}:{m.group('line')}:{m.group('col')}: {m.group('sev')}: {m.group('msg')}")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--build-dir", required=True, help="a build directory with compile_commands.json")
    ap.add_argument("--full", action="store_true", help="every unit")
    ap.add_argument("--analyzer", action="store_true", help="add clang-analyzer-* (with --full, before a release)")
    ap.add_argument("--cppcheck-only", action="store_true", help="run cppcheck alone (other presets, A12)")
    ap.add_argument("--hook", action="store_true", help="run as the Claude Code Stop hook")
    ap.add_argument("--test-dir", default="tests", help="where the units that check a changed header live")
    ap.add_argument("--clang-tidy")
    ap.add_argument("--cppcheck")
    ap.add_argument("--timeout", type=int, default=600, help="seconds per clang-tidy unit")
    args = ap.parse_args()
    if args.hook:
        sys.stdin.read()  # the hook's JSON; nothing in it changes what is checked

    start = Path(os.environ.get("CLAUDE_PROJECT_DIR") or Path.cwd())
    root = Path(git(start, "rev-parse", "--show-toplevel")[0])
    build_dir = (root / args.build_dir).resolve()
    changed = set() if args.full else changed_files(root)
    if not args.full and not changed:
        return 0
    db = build_dir / "compile_commands.json"
    if not db.exists():
        print(f"lint: {db} is missing: configure the preset with CMAKE_EXPORT_COMPILE_COMMANDS=ON", file=sys.stderr)
        return 2 if args.hook else 1

    entries = json.loads(db.read_text(encoding="utf-8"))
    kept = [e for e in entries if not SKIP_DEFINE.search(e.get("command") or " ".join(e.get("arguments", [])))]
    db_dir = build_dir
    if len(kept) < len(entries):
        db_dir = build_dir / "lint-db"
        db_dir.mkdir(exist_ok=True)
        (db_dir / "compile_commands.json").write_text(json.dumps(kept, indent=1), encoding="utf-8")
        entries = kept
    skip = (norm(build_dir) + os.sep, )
    units = sorted({norm(Path(e["directory"]) / e["file"]) for e in entries
                    if norm(Path(e["directory"]) / e["file"]).startswith(norm(root) + os.sep)
                    and not norm(Path(e["directory"]) / e["file"]).startswith(skip)})
    picked, notes = (set(units), []) if args.full else select_units(root, units, changed, args.test_dir)

    # Same changed contents and configuration as the last run: give the last result instead of running again.
    key = hashlib.sha256()
    configs = [str(root / n) for n in git(root, "ls-files", "--cached", "--others", "--exclude-standard", "--",
                                          ".clang-tidy", "**/.clang-tidy")]
    for f in sorted(changed) + sorted(configs) + [__file__]:
        key.update(f.encode())
        if os.path.exists(f):
            key.update(Path(f).read_bytes())
    key = key.hexdigest()
    cache = build_dir / "lint-cache.json"
    cached = json.loads(cache.read_text()) if cache.exists() and not args.full else {}
    if cached.get("key") == key:
        report = cached["report"]
    else:
        env = dict(os.environ)
        if needs_msvc(entries):
            env = msvc_environment() or env
        cppcheck_exe = find_cppcheck(args.cppcheck)
        clang_tidy_exe = find_tool("clang-tidy", args.clang_tidy)
        keep = (lambda f: f.startswith(norm(root) + os.sep) and not f.startswith(skip)) if args.full \
            else (lambda f: f in changed)
        with concurrent.futures.ThreadPoolExecutor(os.cpu_count()) as pool:
            jobs = [pool.submit(tidy, clang_tidy_exe, db_dir, u, args.analyzer, env, args.timeout)
                    for u in ([] if args.cppcheck_only else sorted(picked))]
            text = "\n".join(j.result() for j in jobs)
        notes += [line for line in text.splitlines() if line.startswith("lint: note:")]
        found = findings(text, keep) | findings(cppcheck(cppcheck_exe, build_dir, db_dir, sorted(picked), env), keep)
        report = {"findings": sorted(found), "notes": notes}
        if not args.full:
            cache.write_text(json.dumps({"key": key, "report": report}))

    out = sys.stderr if args.hook else sys.stdout
    for n in report["notes"]:
        print(n, file=out)
    for f in report["findings"]:
        print(f, file=out)
    if report["findings"]:
        print(f"lint: {len(report['findings'])} finding(s). Fix each, or suppress it inline on its line with the "
              f"check name (the cpp-analysis skill).", file=out)
        return 2 if args.hook else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
