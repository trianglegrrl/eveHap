"""``evehap version``: the version and the bundled resources (moved from ``evehap.cli``,
TASKS.md I4)."""

from pathlib import Path

import click

from evehap import __version__
from evehap.downloads import DOWNLOAD_RESOURCES
from evehap.inputs import BUNDLED_RSRS
from evehap.notice import bundled_sources
from evehap.output.result import as_typed_line
from evehap.resources import PACKAGE_DIR, TREE_TYPES
from evehap.run import BUNDLED_REFERENCE

# Legacy aliases for backwards compatibility (cast to Path for type safety)
BUNDLED_TREE_RSRS: Path = Path(TREE_TYPES["rsrs"]["tree"])
BUNDLED_TREE_RCRS: Path = Path(TREE_TYPES["rcrs"]["tree"])
DEFAULT_WEIGHTS: Path = Path(TREE_TYPES["rsrs"]["weights"])


@click.command()
def version() -> None:
    """Show version information and bundled resources."""
    click.echo(f"eveHap v{__version__}")
    click.echo(f"Package directory: {as_typed_line(str(PACKAGE_DIR))}")

    # Show bundled resources (always available, no download required)
    click.echo("\nBundled resources (offline-ready):")
    _echo_trees()
    _echo_references()
    _echo_sources()
    _echo_usage()


def _echo_trees() -> None:
    """The bundled trees, each with its file and size."""
    click.echo("\n  Phylotrees:")
    for alias, path in [
        ("rsrs", BUNDLED_TREE_RSRS),
        ("rcrs", BUNDLED_TREE_RCRS),
        ("rcrs17", Path(TREE_TYPES["rcrs17"]["tree"])),
    ]:
        if path.exists():
            size_kb = path.stat().st_size / 1024
            click.echo(f"    ✓ --tree-type {alias}  ({path.name}, {size_kb:.1f} KB)")
        else:
            click.echo(f"    ✗ --tree-type {alias}  (not found)")


def _echo_references() -> None:
    """The bundled rCRS and RSRS, each with its size."""
    click.echo("\n  References:")
    if BUNDLED_REFERENCE.exists():
        size_kb = BUNDLED_REFERENCE.stat().st_size / 1024
        click.echo(
            f"    ✓ {BUNDLED_REFERENCE.name}  (the rCRS every input is read against, "
            f"{size_kb:.1f} KB)"
        )
    else:
        click.echo(f"    ✗ {BUNDLED_REFERENCE.name}  (not found)")
    if BUNDLED_RSRS.exists():
        size_kb = BUNDLED_RSRS.stat().st_size / 1024
        shown = as_typed_line(str(BUNDLED_RSRS))
        click.echo(f"    ✓ {BUNDLED_RSRS.name}  ({shown}, {size_kb:.1f} KB)")
    else:
        click.echo(f"    ✗ {BUNDLED_RSRS.name}  (not found)")


def _echo_sources() -> None:
    """Where each bundled file comes from, and what can be downloaded."""
    click.echo("\n  Sources (full notices: evehap/data/NOTICE):")
    for source in bundled_sources():
        click.echo(
            f"    Source: {source.file}  {source.source}  ({source.short_commit}; {source.short_licence})"
        )

    click.echo("\nDownloadable resources:")
    for name, info in DOWNLOAD_RESOURCES.items():
        click.echo(f"    {name}: {info['description']}")


def _echo_usage() -> None:
    """Two example commands."""
    click.echo("\nExample usage:")
    click.echo("  # Using bundled resources (offline-ready):")
    click.echo("  evehap classify sample.bam")
    click.echo("")
    click.echo("  # Download and use the mitoLeaf tree (6,409 nodes):")
    click.echo("  evehap download --outdir ./evehap_data/")
    click.echo(
        "  evehap classify sample.bam --tree-type mitoleaf "
        "--tree ./evehap_data/mitoleaf_tree.json"
    )
