"""BioToolsKit local execution engine."""

from importlib.metadata import PackageNotFoundError, version

try:
    # pyproject.toml is the single version source for installed distributions.
    __version__ = version("biotoolskit-dock")
except PackageNotFoundError:
    # Avoid advertising a duplicated/stale version for uninstalled source trees.
    __version__ = "0+unknown"
