"""Running external commands with logging, and tool path resolution."""

import os
import shutil
import subprocess
import sys
import time

# Log directory, set by init_logging(). If None, commands are not logged.
LOG_DIR = None

# Tool name -> executable. Overridden by set_tool_paths().
TOOLS = {
    "muscle": "muscle5",
    "usearch": "usearch",
    "hmmbuild": "hmmbuild",
    "hmmsearch": "hmmsearch",
    "hmmalign": "hmmalign",
    "jackhmmer": "jackhmmer",
    "makeblastdb": "makeblastdb",
    "blastp": "blastp",
    "mcl": "mcl",
    "diamond": "diamond",
}


def init_logging(log_dir):
    global LOG_DIR
    LOG_DIR = log_dir
    os.makedirs(log_dir, exist_ok=True)


def set_tool_paths(muscle=None, usearch=None, hmmer_dir=None, blast_dir=None, mcl=None,
                   diamond=None):
    if muscle:
        TOOLS["muscle"] = muscle
    if usearch:
        TOOLS["usearch"] = usearch
    if hmmer_dir:
        for name in ["hmmbuild", "hmmsearch", "hmmalign", "jackhmmer"]:
            TOOLS[name] = os.path.join(hmmer_dir, name)
    if blast_dir:
        for name in ["makeblastdb", "blastp"]:
            TOOLS[name] = os.path.join(blast_dir, name)
    if mcl:
        TOOLS["mcl"] = mcl
    if diamond:
        TOOLS["diamond"] = diamond


def tool(name):
    return TOOLS[name]


def find_missing_tools():
    """Return list of (name, executable) for tools not found."""
    missing = []
    for name in TOOLS:
        exe = TOOLS[name]
        if shutil.which(exe) is None:
            missing.append((name, exe))
    return missing


def command_prefix(exe):
    """Return the list that starts a command line for executable exe.

    A shell script without a '#!' line cannot be executed directly from
    Python, so it is run with sh.
    """
    full_path = shutil.which(exe)
    if full_path is None:
        return [exe]
    f = open(full_path, "rb")
    start = f.read(4)
    f.close()
    if start.startswith(b"#!") or start == b"\x7fELF":
        return [exe]
    return ["sh", full_path]


def log_message(filename, message):
    if LOG_DIR is None:
        return
    f = open(os.path.join(LOG_DIR, filename), "a")
    f.write(message + "\n")
    f.close()


def warn(message):
    sys.stderr.write("WARNING: " + message + "\n")
    log_message("warnings.log", message)


def info(message):
    sys.stderr.write(message + "\n")
    log_message("progress.log", time.strftime("%H:%M:%S") + " " + message)


def tail_of_file(path, n_lines):
    if not os.path.exists(path):
        return ""
    lines = open(path, errors="replace").readlines()
    return "".join(lines[-n_lines:])


def run(cmd, step, stdout_path=None, allow_fail=False):
    """Run cmd (a list of strings). Tool output is appended to log/<step>.out.

    If stdout_path is given, stdout goes there instead and stderr goes to the log.
    On failure, prints the tail of the tool output and exits, unless allow_fail.
    Returns the exit status.
    """
    if LOG_DIR is not None:
        out_path = os.path.join(LOG_DIR, step + ".out")
    else:
        out_path = os.devnull
    cmd = command_prefix(str(cmd[0])) + [str(x) for x in cmd[1:]]
    cmd_text = " ".join(cmd)
    if stdout_path is not None:
        cmd_text += " > " + stdout_path

    t0 = time.time()
    log_f = open(out_path, "a")
    log_f.write("\n### " + cmd_text + "\n")
    log_f.flush()
    if stdout_path is not None:
        out_f = open(stdout_path, "w")
        p = subprocess.run(cmd, stdout=out_f, stderr=log_f)
        out_f.close()
    else:
        p = subprocess.run(cmd, stdout=log_f, stderr=subprocess.STDOUT)
    log_f.close()
    seconds = time.time() - t0
    log_message("commands.log", "%s\t%d\t%.1fs\t%s" % (step, p.returncode, seconds, cmd_text))

    if p.returncode != 0 and not allow_fail:
        sys.stderr.write("\nkitchen_sink ERROR: command failed (exit status %d)\n" % p.returncode)
        sys.stderr.write("  " + cmd_text + "\n")
        sys.stderr.write("Tool output (tail of " + out_path + "):\n")
        sys.stderr.write(tail_of_file(out_path, 20) + "\n")
        sys.exit(1)
    return p.returncode
