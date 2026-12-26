"""
optiMHC: A high-performance rescoring pipeline for immunopeptidomics data
"""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("optimhc")
except PackageNotFoundError:
    # A source-only checkout has no installed distribution metadata.
    __version__ = "0+unknown"
