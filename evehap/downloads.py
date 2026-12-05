"""``evehap download``: reference sequences and phylotree resources from the web.

Moved out of ``evehap.cli`` unchanged (TASKS.md I8); ``evehap.cli`` registers the command
and re-exports the names below.
"""

import http.client
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

import click

# Where get_resource_path looks by default: the package's data directory, as evehap.cli's
DATA_DIR = Path(__file__).parent / "data"

#: What a download raises: no network, an HTTP error or a file not written (OSError,
#: URLError included), a broken response (HTTPException) or a bad URL or size header
#: (ValueError) (TASKS.md B10)
DOWNLOAD_ERRORS = (OSError, http.client.HTTPException, ValueError)

BYTES_PER_MB = 1024 * 1024

# Download resources configuration
# Note: 'dest' is relative path within the download directory
DOWNLOAD_RESOURCES = {
    # Reference sequences from phylotree.org
    "rsrs": {
        "url": "https://www.phylotree.org/resources/RSRS.fasta",
        "filename": "RSRS.fasta",
        "category": "reference",
        "description": "Reconstructed Sapiens Reference Sequence",
    },
    "rcrs": {
        "url": "https://www.phylotree.org/resources/rCRS.fasta",
        "filename": "rCRS.fasta",
        "category": "reference",
        "description": "Revised Cambridge Reference Sequence",
    },
    # mitoLeaf phylotree data from forensicgenomics.github.io
    "mitoleaf-tree": {
        "url": "https://forensicgenomics.github.io/mitoLeaf/data/tree.json",
        "filename": "mitoleaf_tree.json",
        "category": "phylotree",
        "description": "Complete phylotree (JSON format, ~15MB)",
    },
    "mitoleaf-motifs": {
        "url": "https://forensicgenomics.github.io/mitoLeaf/data/hgmotifs.json",
        "filename": "mitoleaf_motifs.json",
        "category": "phylotree",
        "description": "Haplogroup defining mutations",
    },
    "mitoleaf-representatives": {
        "url": "https://forensicgenomics.github.io/mitoLeaf/data/mito_representatives.csv",
        "filename": "mitoleaf_representatives.csv",
        "category": "phylotree",
        "description": "Representative sequences per haplogroup",
    },
}


def get_resource_path(resource_name: str, download_dir: Optional[Path] = None) -> Path:
    """Get the path for a downloadable resource.

    Args:
        resource_name: Name of the resource
        download_dir: Custom download directory (default: package data dir)

    Returns:
        Path to the resource file
    """
    if resource_name not in DOWNLOAD_RESOURCES:
        raise ValueError(f"Unknown resource: {resource_name}")

    info = DOWNLOAD_RESOURCES[resource_name]
    base_dir = download_dir or DATA_DIR

    return base_dir / info["filename"]


def check_for_updates(download_dir: Optional[Path] = None, quiet: bool = True) -> List[str]:
    """Check if any installed resources have updates available.

    Args:
        download_dir: Directory where resources are stored
        quiet: Suppress output

    Returns:
        List of resource names with updates available
    """
    updates = []
    for name, info in DOWNLOAD_RESOURCES.items():
        dest = get_resource_path(name, download_dir)
        if dest.exists():
            if _check_update_available(dest, info["url"]):
                updates.append(name)
                if not quiet:
                    click.echo(f"Update available: {name}", err=True)
    return updates


def _get_remote_metadata(url: str) -> dict:
    """Get remote file metadata (Last-Modified, Content-Length, ETag)."""
    import urllib.request

    try:
        req = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(req, timeout=10) as response:
            return {
                "last_modified": response.headers.get("Last-Modified"),
                "content_length": response.headers.get("Content-Length"),
                "etag": response.headers.get("ETag"),
            }
    except DOWNLOAD_ERRORS:  # no metadata: the download itself reports the failure
        return {}


def _size_mb(metadata: dict) -> Optional[float]:
    """The size in MB from a HEAD reply's Content-Length; None if the server sent none
    or not a whole number (a download goes on without a size line)."""
    length = metadata.get("content_length")
    if length is None or not str(length).strip().isdigit():
        return None
    return int(length) / BYTES_PER_MB


def _save_metadata(dest: Path, metadata: dict) -> None:
    """Save download metadata alongside the file."""
    import json
    from datetime import datetime

    meta_file = dest.parent / f".{dest.name}.meta"
    metadata["downloaded_at"] = datetime.now().isoformat()
    with open(meta_file, "w") as f:
        json.dump(metadata, f, indent=2)


def _load_metadata(dest: Path) -> Dict[str, Any]:
    """Load saved metadata for a file."""
    import json

    meta_file = dest.parent / f".{dest.name}.meta"
    if meta_file.exists():
        with open(meta_file) as f:
            result: Dict[str, Any] = json.load(f)
            return result
    return {}


def _check_update_available(dest: Path, url: str) -> bool:
    """Check if remote file is newer than local."""
    local_meta = _load_metadata(dest)
    if not local_meta:
        return True  # No metadata = needs download

    remote_meta = _get_remote_metadata(url)
    if not remote_meta:
        return False  # Can't check = assume up to date

    # Compare by ETag first
    if local_meta.get("etag") and remote_meta.get("etag"):
        return bool(local_meta["etag"] != remote_meta["etag"])

    # Compare by Last-Modified
    if local_meta.get("last_modified") and remote_meta.get("last_modified"):
        return bool(local_meta["last_modified"] != remote_meta["last_modified"])

    # Compare by Content-Length as fallback
    if local_meta.get("content_length") and remote_meta.get("content_length"):
        return bool(local_meta["content_length"] != remote_meta["content_length"])

    return False


@click.command()
@click.option(
    "--outdir",
    "-o",
    type=click.Path(),
    required=True,
    help="REQUIRED: Directory to save downloaded files",
)
@click.option(
    "--category",
    type=click.Choice(["all", "reference", "phylotree"]),
    default="all",
    help="Category of resources to download (default: all)",
)
@click.option(
    "--resource",
    multiple=True,
    help="Specific resource(s) to download (can be used multiple times)",
)
@click.option(
    "--force",
    is_flag=True,
    help="Overwrite existing files",
)
@click.option(
    "--check-updates",
    is_flag=True,
    help="Check for updates in --outdir without downloading",
)
@click.option(
    "--list",
    "list_resources",
    is_flag=True,
    help="List available resources",
)
def download(
    outdir: str,
    category: str,
    resource: tuple,
    force: bool,
    check_updates: bool,
    list_resources: bool,
) -> None:
    """Download reference sequences and phylotree resources.

    Downloads from phylotree.org and forensicgenomics.github.io/mitoLeaf
    to the specified output directory.

    Examples:
        evehap download --outdir ./evehap_data/
        evehap download --outdir ./data/ --resource mitoleaf-tree
        evehap download --outdir ./data/ --check-updates

    Then use with classify:
        evehap classify sample.bam --tree-type rcrs --tree ./evehap_data/mitoleaf_tree.json
            --reference ./evehap_data/rCRS.fasta
    """
    import urllib.error
    import urllib.request

    download_dir = Path(outdir)

    # List mode
    if list_resources:
        click.echo("Available resources for download:\n")
        for cat in ["reference", "phylotree"]:
            click.echo(f"[{cat}]")
            for name, info in DOWNLOAD_RESOURCES.items():
                if info["category"] == cat:
                    dest = download_dir / info["filename"]
                    status = "✓" if dest.exists() else "✗"
                    click.echo(f"  {status} {name}: {info['description']}")
                    click.echo(f"      → {info['filename']}")
            click.echo()
        return

    # Determine which resources to download
    if resource:
        # Specific resources requested
        resources_to_download = {
            name: info for name, info in DOWNLOAD_RESOURCES.items() if name in resource
        }
        missing = set(resource) - set(resources_to_download.keys())
        if missing:
            click.echo(f"Error: Unknown resources: {', '.join(missing)}", err=True)
            click.echo("", err=True)
            click.echo("Use --list to see available resources:", err=True)
            click.echo(f"  evehap download --outdir {outdir} --list", err=True)
            sys.exit(1)
    else:
        # Filter by category
        resources_to_download = {
            name: info
            for name, info in DOWNLOAD_RESOURCES.items()
            if category == "all" or info["category"] == category
        }

    # Check updates mode
    if check_updates:
        click.echo(f"Checking for updates in {download_dir}...\n")
        updates_available = []
        for name, info in resources_to_download.items():
            dest = download_dir / info["filename"]
            if not dest.exists():
                click.echo(f"  ✗ {name}: Not downloaded")
                updates_available.append(name)
            elif _check_update_available(dest, info["url"]):
                click.echo(f"  ↑ {name}: Update available")
                updates_available.append(name)
            else:
                click.echo(f"  ✓ {name}: Up to date")

        if updates_available:
            resources_arg = " --resource ".join(updates_available)
            click.echo("\nTo update, run:")
            click.echo(f"  evehap download --outdir {outdir} --resource {resources_arg} --force")
        return

    # Ensure download directory exists
    download_dir.mkdir(parents=True, exist_ok=True)

    # Download resources
    downloaded_files = []
    for name, info in resources_to_download.items():
        dest = download_dir / info["filename"]
        url = info["url"]

        if dest.exists() and not force:
            click.echo(f"✓ {name}: Already exists at {dest}")
            downloaded_files.append((name, dest))
            continue

        click.echo(f"↓ Downloading {name}...")
        click.echo(f"   {url}")

        try:
            # Get metadata first
            remote_meta = _get_remote_metadata(url)
            size_mb = _size_mb(remote_meta)
            if size_mb is not None and size_mb > 1:
                click.echo(f"   Size: {size_mb:.1f} MB")

            with urllib.request.urlopen(url, timeout=60) as response:
                content = response.read()

            with open(dest, "wb") as f:
                f.write(content)

            # Save metadata for update checking
            _save_metadata(dest, remote_meta)

            click.echo(f"  ✓ Downloaded ({len(content) / 1024:.1f} KB)")
            downloaded_files.append((name, dest))

        except urllib.error.URLError as e:
            click.echo(f"  ✗ Failed: {e}", err=True)
            click.echo("     Check your network connection and try again.", err=True)
        except DOWNLOAD_ERRORS as e:
            click.echo(f"  ✗ Error: {e}", err=True)

    # Show summary
    click.echo(f"\nDownloaded to: {download_dir.absolute()}")
    click.echo("\nUse with classify:")

    tree_file = download_dir / "mitoleaf_tree.json"
    ref_file = download_dir / "rCRS.fasta"

    if tree_file.exists() and ref_file.exists():
        click.echo(
            f"  evehap classify sample.bam --tree-type rcrs --tree {tree_file} "
            f"--reference {ref_file}"
        )
    elif tree_file.exists():
        click.echo(f"  evehap classify sample.bam --tree-type rcrs --tree {tree_file}")
    else:
        click.echo("  evehap classify sample.bam --tree-type rcrs  # bundled resources")
