"""Entry point for the standalone build.

The packaged program is meant to be double-clicked by someone who has never opened a
terminal, so there is no console window: with no arguments it starts the app and opens a
browser, and the page itself offers a way to quit. A DNA file dropped onto the icon arrives
as a single argument and is loaded straight away. Anything else is handed to the ordinary
command line, so the one file is still the whole tool:

    gene-browser.exe                      start the app, pick your file in the browser
    gene-browser.exe my-dna.zip           start the app with that file loaded
    gene-browser.exe analyze my-dna.zip   any genebrowser command

With no console there is nowhere to print, so anything that stops the program before the
page opens - a busy port, an unreadable file - is shown in a message box instead.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

DEFAULT_PORT = "8766"
COMMANDS = {"analyze", "info", "serve", "traits", "db"}


def windowed() -> bool:
    """True when this program has no console of its own to print to."""
    if sys.stdout is None or sys.stderr is None:
        return True
    if os.name != "nt":
        return False
    try:
        import ctypes

        return ctypes.windll.kernel32.GetConsoleWindow() == 0
    except Exception:  # noqa: BLE001 - treat an unknown environment as a normal console
        return False


def _streams() -> None:
    """A windowed build has no stdout or stderr; give the libraries somewhere to write."""
    for name in ("stdout", "stderr"):
        if getattr(sys, name, None) is None:
            setattr(sys, name, open(os.devnull, "w", encoding="utf-8"))  # noqa: SIM115


def _say(title: str, text: str) -> None:
    if windowed() and os.name == "nt":
        try:
            import ctypes

            ctypes.windll.user32.MessageBoxW(None, text, title, 0x10)  # MB_ICONERROR
            return
        except Exception:  # noqa: BLE001, S110 - no dialog available; print instead
            pass
    print(f"{title}: {text}", file=sys.stderr)


def _argv(args: list[str]) -> list[str]:
    app = ["--app-mode"] if windowed() else []
    if not args:
        return ["serve", "--port", DEFAULT_PORT, *app]
    if args[0] == "serve":
        return [*args, *app]
    if args[0] in COMMANDS or args[0].startswith("-"):
        return args
    # A file dropped on the icon, or a path typed first.
    if Path(args[0]).exists():
        return ["serve", "--port", DEFAULT_PORT, *app, *args]
    return args


def main() -> int:
    _streams()
    from genebrowser.cli import main as cli

    try:
        cli.main(args=_argv(sys.argv[1:]), prog_name="gene-browser", standalone_mode=False)
    except SystemExit as e:
        return int(e.code or 0)
    except KeyboardInterrupt:
        return 0
    except Exception as e:  # noqa: BLE001 - there is no console to show a traceback in
        _say("Gene Browser could not start", f"{type(e).__name__}: {e}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
