"""Record of a run beside its results (run_info.tsv): what was run, with which versions, when. Not a result file."""
import datetime
import importlib.metadata
import os
import platform
import shlex
import subprocess
import sys

from . import __version__


def _now():
    return datetime.datetime.now().astimezone().isoformat(sep=" ", timespec="seconds")


def tool_version(cmd):
    """cmd: (tool, command). Version line of diamond ('diamond version 2.1.9') or hmmsearch ('HMMER 3.4 (Aug 2023)')."""
    try:
        text = subprocess.run([cmd[1], "-h" if cmd[0] == "hmmsearch" else "version"], capture_output=True, text=True,
                              stdin=subprocess.DEVNULL).stdout
    except OSError:
        return "not found"
    lines = [l.strip("# ").strip() for l in text.splitlines()]
    if cmd[0] == "hmmsearch":
        lines = [l.split(";")[0] for l in lines if l.startswith("HMMER")]
    return lines[0] if lines else "unknown"


def _package_version(name):
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "not installed"


def path_for(out):
    """<folder>/run_info.tsv for an output folder, <out without extension>.run_info.tsv for an output file."""
    return os.path.join(out, "run_info.tsv") if os.path.isdir(out) else os.path.splitext(out)[0] + ".run_info.tsv"


def read(path):
    if not os.path.exists(path):
        return {}
    with open(path) as fh:
        return dict(l.rstrip("\n").split("\t", 1) for l in fh if "\t" in l)


def note_earlier_results(out, result, reuse=False):
    """One line when result (a file in or at out) is there from an earlier run. The run goes on."""
    if not os.path.exists(result):
        return
    when = read(path_for(out)).get("started")
    when = f" (run of {when})" if when else ""
    if reuse:
        msg = f"note: {out} has earlier results{when}: finished searches are used again, the result tables are written anew"
    else:
        msg = f"warning: {out} has earlier results{when}, which this run overwrites"
    print(f"[mexverify] {msg}", file=sys.stderr, flush=True)


class Record:
    """with Record(...): writes the file with status 'running', then 'finished' or 'failed' at the end."""

    def __init__(self, path, argv, options, tools=(), packages=(), samples=()):
        self.path = path
        self.rows = [("mexverify", __version__),
                     ("command", shlex.join(["mexverify", *argv])),
                     ("working_directory", os.getcwd()),
                     ("status", "running"), ("started", _now()), ("finished", ""),
                     ("python", platform.python_version()), ("system", f"{platform.system()} {platform.machine()}")]
        self.rows += [(name, tool_version((name, cmd))) for name, cmd in tools]
        self.rows += [(name, _package_version(name)) for name in packages]
        self.rows += [(f"option:{k}", v) for k, v in sorted(options.items()) if k != "cmd"]
        self.rows += [(f"species:{sp}", f"{genome} ; {gff}") for sp, genome, gff in samples]

    def _write(self):
        with open(self.path, "w") as w:
            w.write("item\tvalue\n")
            for k, v in self.rows:
                w.write(f"{k}\t{'' if v is None else v}\n")

    def _set(self, **new):
        self.rows = [(k, new.get(k, v)) for k, v in self.rows]
        self._write()

    def __enter__(self):
        self._write()
        return self

    def __exit__(self, kind, *_):
        self._set(status="failed" if kind else "finished", finished=_now())
