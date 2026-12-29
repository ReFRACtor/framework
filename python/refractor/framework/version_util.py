import os
import re
import shutil
import subprocess
import sys

class VersionError(Exception):
    pass

def _run(*command):
    """The output of a command as text, or None if it fails. A name in it need not be UTF-8."""
    try:
        res = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, check=False)
    except OSError as exc:
        raise VersionError(f"{command[0]} command not found") from exc
    return res.stdout.decode("utf-8", errors="replace") if res.returncode == 0 else None

def _get_svn_version(source_path):
    "Get version information for a Subversion checkout. Due to the slow speed of svnversion, this will not return any indication if the source has been modified."

    info = _run("svn", "info", source_path)
    if info is None:
        return None
    svn_path = re.search(r"^URL: (.*)$", info, re.MULTILINE)
    svn_revision = re.search(r"^Revision: (.*)$", info, re.MULTILINE)
    if svn_path is None or svn_revision is None:
        return None

    revision = svn_revision.group(1).strip()
    for kind in ("tags", "branches"):
        name = re.search(kind + r"/([^/\s]+)", svn_path.group(1))
        if name:
            return f"SVN-{name.group(1)}-{revision}"
    return f"SVN-{revision}"

def _get_git_version(source_path):
    "Get version information for a git clone"

    git = ("git", "-C", source_path)
    # A repository without a commit has none
    commit = (_run(*git, "rev-parse", "--verify", "--short", "HEAD") or "(no commit)").strip()
    branch = _run(*git, "symbolic-ref", "HEAD")
    branch = "(no branch)" if branch is None else branch.strip().removeprefix("refs/heads/")

    status = _run(*git, "status", "--porcelain", "-uno")
    if status is None:
        modified = "?"
    else:
        modified = "M" if status.strip() else ""

    return f"GIT-{branch}-{commit}{modified}"

def source_version(source_path):
    """Retrieves version information for a GIT or Subversion directory. The returned string includes branch names as
    well as a revision number or hash. We first check if the path is a git clone, failing that we try subversion.
    None if the path doesn't exist or is neither."""

    if not os.path.exists(source_path):
        return None

    if shutil.which("git") and _run("git", "-C", source_path, "rev-parse", "--git-dir") is not None:
        return _get_git_version(source_path)
    if shutil.which("svn"):
        return _get_svn_version(source_path)
    return None

def binary_version(binary_filename):
    "Query a L2 binary to get the compiled in version information"

    output = _run(binary_filename, "-v")

    # L2 spits out several lines of version information when called with -v
    # If the first line is not as expected then this is not a l2 binary
    if output is None or not output.startswith("Major version:"):
        return None

    values = [ line.split(":", 1)[1].strip() for line in output.splitlines() if ":" in line ]
    values += [ None ] * (3 - len(values))
    return tuple(values[:3])


__all__ = [
    "VersionError",
    "binary_version",
    "source_version",
]


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Please supply a path to a Git or Subversion repository", file=sys.stderr)
        sys.exit(1)

    # A source tree without its repository, such as a release's archive
    print(source_version(sys.argv[1]) or "unknown")
