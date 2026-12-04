"""Run a command in CI and, if it fails, write its last lines into an annotation of the job.

The log of a job on GitHub is read only by those signed in with rights to the repository; its
annotations are public (roadmap 0.1-14). A step run through this script shows its output as
usual and, on failure, an annotation with the exit code and the last lines, so that the reason
of a failure on Windows is seen without opening the log. A process that dies without a message,
as one in which C code fails, leaves its exit code there: 3221225477 is an access violation.

Usage: python scripts/ci_run.py COMMAND [ARGUMENT ...]
"""

import collections
import subprocess
import sys

LINES = 20
"""How many last lines of the output go into the annotation."""


def annotation(code: int, lines) -> str:
    """A workflow command of GitHub: an error with the exit code as title and the lines as text."""
    text = "\n".join(lines) or "(no output)"
    text = text.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
    return f"::error title=exit code {code}::{text}"


def main(argv: list[str]) -> int:
    """Run `argv`; exit code 0 when it succeeds, 1 with the annotation when it fails, 2 without one."""
    if not argv:
        print("Usage: python scripts/ci_run.py COMMAND [ARGUMENT ...]", file=sys.stderr)
        return 2
    sys.stdout.reconfigure(errors="backslashreplace")
    tail = collections.deque(maxlen=LINES)
    with subprocess.Popen(argv, stdout=subprocess.PIPE, stderr=subprocess.STDOUT) as process:
        for raw in process.stdout:
            line = raw.decode("utf-8", errors="backslashreplace").rstrip("\r\n")
            print(line, flush=True)
            tail.append(line)
    if process.returncode == 0:
        return 0
    print(annotation(process.returncode, tail), flush=True)
    return 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
