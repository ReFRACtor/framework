# Tests of refractor.framework.version_util, which CMake runs at configure
# time to name the source version (plan FT9 step 5). The git cases use a
# repository made in tmp_path, the subversion ones a fake "svn" on PATH
# (subversion isn't installed here), the binary ones a fake L2 program.
import os
import stat
import subprocess
import sys

from test_support import *
from refractor.framework import version_util


# Origin: plan FT9 step 5
def _git(path, *args):
    env = dict(os.environ, GIT_AUTHOR_NAME="a", GIT_AUTHOR_EMAIL="a@b",
               GIT_COMMITTER_NAME="a", GIT_COMMITTER_EMAIL="a@b",
               GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_SYSTEM=os.devnull)
    return subprocess.run(["git", *args], cwd=path, env=env, check=True,
                          capture_output=True, text=True).stdout.strip()


def _script(path, text):
    path.write_text("#!/bin/sh\n" + text)
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


@pytest.fixture
def repo(tmp_path):
    r = tmp_path / "repo"
    r.mkdir()
    _git(r, "init", "-q", "-b", "main")
    (r / "a.txt").write_text("one\n")
    _git(r, "add", "a.txt")
    _git(r, "commit", "-q", "-m", "first")
    return r


# Origin: plan FT9 step 5
def test_source_version_of_a_missing_path_is_none(tmp_path):
    assert version_util.source_version(str(tmp_path / "missing")) is None


# Origin: plan FT9 step 5
def test_source_version_git_clean_branch(repo):
    cwd = os.getcwd()
    v = version_util.source_version(str(repo))
    assert os.getcwd() == cwd
    head = _git(repo, "rev-parse", "HEAD")
    assert v == "GIT-main-" + head[:7]


# Origin: plan FT9 step 5: "M" is appended for a modified tracked file;
# an untracked file does not count (status -uno)
def test_source_version_git_modified(repo):
    head = _git(repo, "rev-parse", "HEAD")[:7]
    (repo / "new.txt").write_text("untracked\n")
    assert version_util.source_version(str(repo)) == "GIT-main-" + head
    (repo / "a.txt").write_text("two\n")
    assert version_util.source_version(str(repo)) == "GIT-main-" + head + "M"


# Origin: plan FT9 step 5: a branch name with a slash keeps it
def test_source_version_git_other_branch_and_detached(repo):
    head = _git(repo, "rev-parse", "HEAD")[:7]
    _git(repo, "checkout", "-q", "-b", "feature/x")
    assert version_util.source_version(str(repo)) == "GIT-feature/x-" + head
    _git(repo, "checkout", "-q", "--detach")
    assert version_util.source_version(str(repo)) == "GIT-(no branch)-" + head


# Origin: plan FT9 step 5: a subdirectory of a repository is part of it
def test_source_version_git_subdirectory(repo):
    sub = repo / "sub"
    sub.mkdir()
    head = _git(repo, "rev-parse", "HEAD")[:7]
    assert version_util.source_version(str(sub)) == "GIT-main-" + head


# Origin: review pass 1 of 2026-12, P14: a source tree that is no clone (a
# release's archive) stopped the configure step
def test_source_version_without_a_repository(tmp_path):
    d = tmp_path / "plain"
    d.mkdir()
    assert version_util.source_version(str(d)) is None
    r = subprocess.run([sys.executable, version_util.__file__, str(d)], check=False, capture_output=True, text=True, cwd=tmp_path)
    assert (r.returncode, r.stdout) == (0, "unknown\n")


# Origin: review pass 1 of 2026-12, P14: a repository without a commit
def test_source_version_without_a_commit(tmp_path):
    _git(tmp_path, "init", "-q", "-b", "main")
    assert version_util.source_version(str(tmp_path)) == "GIT-main-(no commit)"


# Origin: plan FT9 step 5: neither git nor svn on PATH
def test_source_version_without_git_or_svn(repo, monkeypatch):
    monkeypatch.setenv("PATH", "/nonexistent")
    assert version_util.source_version(str(repo)) is None
    with pytest.raises(version_util.VersionError, match="git command not found"):
        version_util._get_git_version(str(repo))
    with pytest.raises(version_util.VersionError, match="svn command not found"):
        version_util._get_svn_version(str(repo))


def _fake_svn(tmp_path, monkeypatch, lines):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    _script(bindir / "svn", "".join("echo '%s'\n" % ln for ln in lines))
    # a directory that is not a git repository: git is not found either
    monkeypatch.setenv("PATH", str(bindir))
    work = tmp_path / "work"
    work.mkdir()
    return str(work)


# Origin: plan FT9 step 5
@pytest.mark.parametrize("url,expected", [
    ("https://host/repo/trunk", "SVN-345"),
    ("https://host/repo/tags/v1.2", "SVN-v1.2-345"),
    ("https://host/repo/tags/v1.2/sub/dir", "SVN-v1.2-345"),
    ("https://host/repo/branches/dev", "SVN-dev-345"),
])
def test_source_version_svn(tmp_path, monkeypatch, url, expected):
    work = _fake_svn(tmp_path, monkeypatch,
                     ["Path: x", "URL: " + url, "Revision: 345"])
    assert version_util.source_version(work) == expected


# Origin: plan FT9 step 5: no URL line, so not a working copy
def test_source_version_svn_not_a_working_copy(tmp_path, monkeypatch):
    work = _fake_svn(tmp_path, monkeypatch, ["svn: E155007: not a working copy"])
    assert version_util.source_version(work) is None


# Origin: plan FT9 step 5
def test_binary_version(tmp_path):
    full = _script(tmp_path / "l2full", "echo 'Major version: 5'\n"
                   "echo 'CM version: 7.1'\necho 'Lua version: 5.3'\n")
    nolua = _script(tmp_path / "l2nolua", "echo 'Major version: 5'\n"
                    "echo 'CM version: 7.1'\n")
    other = _script(tmp_path / "other", "echo 'hello'\n")
    failing = _script(tmp_path / "failing", "echo 'Major version: 5'\nexit 3\n")
    assert version_util.binary_version(str(full)) == ("5", "7.1", "5.3")
    assert version_util.binary_version(str(nolua)) == ("5", "7.1", None)
    assert version_util.binary_version(str(other)) is None
    assert version_util.binary_version(str(failing)) is None


# Origin: plan FT9 step 5: the module run as a program, as CMake does
def test_run_as_program(repo, tmp_path):
    head = _git(repo, "rev-parse", "HEAD")[:7]
    r = subprocess.run([sys.executable, version_util.__file__, str(repo)],
                       capture_output=True, text=True, cwd=tmp_path)
    assert r.returncode == 0
    assert r.stdout.strip() == "GIT-main-" + head
    r = subprocess.run([sys.executable, version_util.__file__],
                       capture_output=True, text=True, cwd=tmp_path)
    assert r.returncode == 1
    assert "Please supply a path" in r.stderr
