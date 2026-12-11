"""--dry-run for the access commands: search as usual, then report what a run would fetch, without fetching it."""

import argparse


def add_dry_run_argument(parser: argparse.ArgumentParser, unit: str = "scenes") -> None:
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help=f"Search and write the granule CSV as usual, then report how many {unit} would be downloaded or "
        "read remotely (and how much), without logging in, downloading or converting anything.",
    )


def print_dry_run(lines: dict[str, str]) -> None:
    """Print a dry run's report, one labelled line each, e.g. {"Download": "12 files, 4.8 GB"}."""
    print("\nDry run: nothing was downloaded or converted. A run would:")
    width = max(map(len, lines), default=0)
    for label, text in lines.items():
        print(f"  {label + ':':<{width + 1}} {text}")


def size_text(mb: float) -> str:
    """Size from MB, e.g. 255.1 GB, or 18.3 MB under 1 GB."""
    return f"{mb / 1e3:,.1f} GB" if mb >= 1e3 else f"{mb:,.1f} MB"


def download_text(
    count: int, mb: float, files: str = "files", approx: bool = False
) -> str:
    """The Download line, e.g. "12 files, 4.8 GB" ("~4.8 GB" if approx), or "nothing"."""
    if not count:
        return "nothing"
    return f"{count} {files}, {'~' if approx else ''}{size_text(mb)}"
