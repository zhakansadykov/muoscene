r"""Paths that the C code inside Mulder can open on Windows: short names for letters outside ASCII.

Mulder 0.3.7 opens its cache of physics tables, and PUMAS inside it the temporary files of a
compilation, with `fopen` of the C runtime and gives it the path as UTF-8 bytes; Windows reads
those bytes in its ANSI code page. A path with a letter outside ASCII — the home folder
`C:\Users\Имя` of a user whose name is written in Cyrillic letters, and the cache and the
temporary folder under it — then names a folder that does not exist, `fopen` returns NULL, Mulder
passes it on, and the process ends without a message in the middle of the first calculation.
The job `install` on Windows, 4 December 2026, died so 20 s into `muoscene plan` with the caches
under a folder named in Cyrillic letters (roadmap 0.1-14, `docs/notes/install.md`).

On Windows `import muoscene` therefore gives Mulder the short (8.3) name of such a folder — ASCII,
the same folder: `MULDER_CACHE` for the cache, `TMP` and `TEMP` for the temporary files, in this
process and its children. Nothing changes where the paths are ASCII, where Windows uses UTF-8 as
its code page, and on other systems. Where a drive keeps no short names, `require` refuses a
calculation with what to set, instead of a process that dies. The geomagnetic field of a date,
whose model file Mulder reads from its own folder, is not covered: `docs/notes/install.md`.

Layer 0.
"""

from __future__ import annotations

import os
from collections.abc import Callable, Mapping

PROBLEM: str | None = None
"""Why Mulder cannot work in this process, set by `apply`; None when it can."""

ADVICE = (
    "Set MULDER_CACHE and TMP to folders named in Latin letters only, for example in cmd:"
    r" mkdir C:\muoscene\tmp, then setx MULDER_CACHE C:\muoscene\cache and setx TMP C:\muoscene\tmp,"
    " and open a new terminal (docs/install.md, section 7)."
)


def folders(environ: Mapping[str, str]) -> dict[tuple[str, ...], str]:
    """The folders Mulder hands to C, by the variables that name them: its cache, the temporary folder.

    The cache: `MULDER_CACHE`, else `.cache/mulder` under `HOME`, as Mulder 0.3.7 resolves it. The
    temporary folder: `TMP`, else `TEMP`, else `USERPROFILE`, as Windows resolves it.
    """
    out = {}
    cache = environ.get("MULDER_CACHE")
    if not cache and environ.get("HOME"):
        cache = os.path.join(environ["HOME"], ".cache", "mulder")
    if cache:
        out[("MULDER_CACHE",)] = cache
    temporary = environ.get("TMP") or environ.get("TEMP") or environ.get("USERPROFILE")
    if temporary:
        out[("TMP", "TEMP")] = temporary
    return out


def ascii_paths(
    environ: Mapping[str, str],
    short_name: Callable[[str], str],
    makedirs: Callable[..., None] = os.makedirs,
) -> tuple[dict[str, str], str | None]:
    """Values to give the variables so that every folder of `folders` is ASCII, and what cannot be.

    A folder outside ASCII is created if it is missing — a short name is given only to what exists
    — and replaced by `short_name` of it. Returns the new values and None, or the values that could
    be found and the message of a refusal naming the folders without a short name.
    """
    values, without = {}, []
    for names, folder in folders(environ).items():
        if folder.isascii():
            continue
        try:
            makedirs(folder, exist_ok=True)
        except OSError:
            pass  # then it has no short name either, and is named below
        short = short_name(folder)
        if short.isascii():
            values.update(dict.fromkeys(names, short))
        else:
            without.append(folder)
    if not without:
        return values, None
    problem = (
        "Mulder cannot open files under " + " and ".join(without) + " on this Windows: the path has"
        " letters outside ASCII and the drive keeps no short (8.3) name for it. " + ADVICE
    )
    return values, problem


def short_name(path: str) -> str:
    """The short (8.3) name Windows keeps for an existing path; the path itself if there is none."""
    import ctypes
    from ctypes import wintypes

    function = ctypes.windll.kernel32.GetShortPathNameW
    function.argtypes = (wintypes.LPCWSTR, wintypes.LPWSTR, wintypes.DWORD)
    function.restype = wintypes.DWORD
    size = function(path, None, 0)
    if size == 0:
        return path
    buffer = ctypes.create_unicode_buffer(size)
    return buffer.value if function(path, buffer, size) else path


def _utf8_code_page() -> bool:
    """Whether Windows reads the bytes of a path as UTF-8 (the option "Beta: Use Unicode UTF-8")."""
    import ctypes

    return ctypes.windll.kernel32.GetACP() == 65001


def apply(environ=os.environ) -> None:
    """On Windows, give Mulder ASCII names of its folders, or keep the reason why that fails."""
    global PROBLEM
    if os.name != "nt" or _utf8_code_page():
        return
    values, PROBLEM = ascii_paths(environ, short_name)
    environ.update(values)


def require() -> None:
    """Refuse a calculation with Mulder that would end the process without a message (RuntimeError)."""
    if PROBLEM is not None:
        raise RuntimeError(PROBLEM)
