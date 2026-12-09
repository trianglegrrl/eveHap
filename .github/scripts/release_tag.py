"""Print whether a release tag (v1.2.3) is a final release: ``true`` or ``false``.

Only a final release publishes: PEP 440 pre-releases (a, b, rc) and dev releases do
not. A local version (v1.0.0+local) is refused, as PyPI does not accept one, and so is
a tag that is not ``v`` followed by a version. Called by release.yml; packaging comes
with build.

Usage: python .github/scripts/release_tag.py TAG
"""

import sys

from packaging.version import InvalidVersion, Version

TAG_PREFIX = "v"


def is_final(tag: str) -> bool:
    """Whether ``tag`` names a final release.

    Raises:
        ValueError: If the tag is not ``v`` and a version, or has a local label
    """
    if not tag.startswith(TAG_PREFIX):
        raise ValueError(f"tag {tag} does not start with {TAG_PREFIX!r}")
    try:
        version = Version(tag[len(TAG_PREFIX) :])
    except InvalidVersion as e:
        raise ValueError(f"tag {tag} is not {TAG_PREFIX} and a PEP 440 version") from e
    if version.local is not None:
        raise ValueError(
            f"tag {tag} has a local version label (+{version.local}); PyPI refuses those"
        )
    return not (version.is_prerelease or version.is_devrelease)


def main(argv: list) -> int:
    if len(argv) != 2:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        return 2
    try:
        final = is_final(argv[1])
    except ValueError as e:
        print(e, file=sys.stderr)
        return 1
    print(str(final).lower())
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
