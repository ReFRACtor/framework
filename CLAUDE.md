# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

@AGENTS.md

## Waiting on background commands

Don't write wait loops that look for a process with `pgrep -f` (or `pkill -f`, or `ps | grep`) on part
of a command line. The pattern is matched against the full command line of every process, including the
shell running the loop itself, whose command line contains the pattern text, so the loop always finds a
match and never ends. Instead:

- Run the long command with `run_in_background` and wait for its completion notification. Don't poll.
- If a loop has to wait for something, test what the command produces: a file it writes, a line in its
  log, or the exit status recorded in its output file. Don't test whether its process is still running.
- If you really must check a process, use the PID: `cmd & pid=$!; while kill -0 $pid 2>/dev/null; do sleep 2; done`.
