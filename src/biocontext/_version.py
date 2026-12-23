"""Package version, read from the installed distribution metadata."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("biocontext-mcp")
except PackageNotFoundError:  # running from a source tree that is not installed
    __version__ = "0+unknown"
