"""Command-line interface: `muoscene check` and `muoscene plan`.

    muoscene check RUN.yaml [--flux] [--draw]
                                         check a configuration: the files, every object, the scene,
                                         where every detector stands, its lines of sight and what it
                                         looks through; with --flux also the flux tables and which
                                         bins have no number; with --draw also the scene in plan and
                                         in section, into scene/ of the current folder
    muoscene plan RUN.yaml [--output FOLDER] [--no-figures] [--strings FILE]
                                         the expected maps, their figures and a report, in a run
                                         folder; the report is report.html, which opens in a browser,
                                         and report.md; --strings gives its texts in another language
    muoscene --version

`python -m muoscene` does the same where the command `muoscene` is not on the path, as often on
Windows. A thin wrapper (decided on 28 November 2026, roadmap 0.1-11): the arguments are parsed
here and the work is done by `muoscene.pipeline`; exceptions become a message and an exit code.

Exit codes: 0 done; 1 the run is refused (the check of the fast path against Mulder); 2 a
mistake in the configuration or in the arguments; 3 an error of the program. The traceback of
Python is shown only with `--debug`.

The commands of later versions (`import-survey`, `scene`, `synth`, `compare`, `invert`) are not in
the help; called, they say which version brings them and exit with 2.

What the program prints is ASCII; values and paths of the user are printed as they are, and a
console that cannot show a character of them (a Windows console in cp1251 or cp437) gets an
escape such as \\u0416 in its place, never an error.

Layer 5.
"""

import argparse
import pathlib
import sys

from muoscene import __version__

COMMANDS = {
    "check": "check a configuration: files, objects, scene, detectors and their lines of sight",
    "plan": "expected maps, their figures and a report, in a run folder",
}
"""The commands of this version and what they do."""
LATER = {
    "import-survey": "version 0.2",
    "scene": "version 0.1.1",
    "synth": "version 0.4",
    "compare": "roadmap task 0.1-16",
    "invert": "version 2.0",
}
"""Commands of later versions, and which brings them (`docs/roadmap.md`)."""
ISSUES = "https://github.com/zhakansadykov/muoscene/issues"


def _streams() -> None:
    for stream in (sys.stdout, sys.stderr):
        reconfigure = getattr(stream, "reconfigure", None)
        if reconfigure is not None:
            try:
                reconfigure(errors="backslashreplace")
            except (ValueError, OSError):  # a stream that is already in use or closed
                pass


def parser() -> argparse.ArgumentParser:
    """The parser of the command line."""
    debug = argparse.ArgumentParser(add_help=False)
    debug.add_argument("--debug", action="store_true", help="show the traceback of Python on an error")
    top = argparse.ArgumentParser(
        prog="muoscene",
        description="Muography scene: expected maps of muon detectors in a scene, from a configuration.",
        epilog="Exit codes: 0 done, 1 run refused, 2 mistake in the configuration, 3 error of the program.",
    )
    top.add_argument("--version", action="version", version=f"muoscene {__version__}")
    sub = top.add_subparsers(dest="command", metavar="{check,plan}")
    check = sub.add_parser("check", help=COMMANDS["check"], parents=[debug], description=COMMANDS["check"])
    check.add_argument("config", help="the configuration of the run (run.yaml)")
    check.add_argument(
        "--flux", action="store_true", help="also build the flux tables and say which bins have no number"
    )
    check.add_argument(
        "--draw",
        action="store_true",
        help="also draw the scene in plan and in section with the detectors, into scene/ of this folder",
    )
    plan = sub.add_parser("plan", help=COMMANDS["plan"], parents=[debug], description=COMMANDS["plan"])
    plan.add_argument("config", help="the configuration of the run (run.yaml)")
    plan.add_argument(
        "--output",
        metavar="FOLDER",
        help="where the run folder is made; by default runs/ in the current folder",
    )
    plan.add_argument("--no-figures", action="store_true", help="write no figures")
    plan.add_argument(
        "--strings",
        metavar="FILE",
        help="a file of the texts of the report in another language (muoscene.report.strings)",
    )
    for name in LATER:
        later = sub.add_parser(name, parents=[debug])
        later.add_argument("config", nargs="?")
    return top


def main(argv=None) -> int:
    """Run the command line `argv` (by default that of the process); returns the exit code."""
    _streams()
    top = parser()
    args = top.parse_args(argv)
    if args.command is None:
        top.print_help()
        return 0
    if args.command in LATER:
        print(
            f"muoscene {args.command}: comes with {LATER[args.command]} (docs/roadmap.md);"
            f" muoscene {__version__} has check and plan",
            file=sys.stderr,
        )
        return 2
    from muoscene.config.loader import ConfigError
    from muoscene.report.strings import StringsError

    try:
        try:
            return _check(args) if args.command == "check" else _plan(args)
        finally:
            sys.stdout.flush()  # what was printed comes before a message, also through a pipe
    except ConfigError as error:
        if args.debug:
            raise
        print(error, file=sys.stderr)
        return 2
    except StringsError as error:
        if args.debug:
            raise
        print(f"muoscene {args.command}: a file of strings: {error}", file=sys.stderr)
        return 2
    except RuntimeError as error:
        if args.debug:
            raise
        print(f"muoscene {args.command}: the run is refused: {error}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print(f"muoscene {args.command}: interrupted", file=sys.stderr)
        return 130
    except Exception as error:
        if args.debug:
            raise
        print(
            f"muoscene {args.command}: an error of the program: {type(error).__name__}: {error}\n"
            f"  Run it again with --debug to see where, and report it at {ISSUES}",
            file=sys.stderr,
        )
        return 3


def _check(args) -> int:
    from muoscene import pipeline

    print(
        f"muoscene check {args.config}" + (" --flux" if args.flux else "") + (" --draw" if args.draw else "")
    )
    checked = pipeline.check(args.config, flux=args.flux)
    print("\n".join(pipeline.describe(checked)))
    if checked.computed is not None:
        print("\n".join(pipeline.bins_without_a_number(checked.computed)))
    if args.draw:  # into scene/ of the current folder, written over at every check: no run folder here
        for path in pipeline.scene_figures(checked.built, pathlib.Path("scene")):
            print(f"Scene drawn: {path}")
    print(f"check passed in {checked.seconds:.1f} s")
    return 0


def _plan(args) -> int:
    from muoscene import pipeline

    command = ["muoscene", "plan", *sys.argv[2:]] if sys.argv[1:2] == ["plan"] else None
    print(f"muoscene plan {args.config}")
    pipeline.plan(
        args.config,
        output=args.output,
        figures_too=not args.no_figures,
        echo=print,
        command=command,
        strings=args.strings,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
