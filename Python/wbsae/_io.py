"""Portable column-store file used for census ("target") data and ydump files.

The Stata package stores the census and the simulated welfare vectors in Mata
binary matrix files so that a single column can be read without loading the
whole data set.  This module provides the same capability with a simple,
language-neutral format that both the Python and the R ports read and write:

    bytes 0-7   : magic  b"WBSAE01\\n"
    bytes 8-15  : uint64 little-endian, length H of the JSON header
    next H bytes: UTF-8 JSON header
                  {"format": "wbsae", "version": 1, "kind": "census"|"ydump",
                   "nrow": N, "columns": [...], "meta": {...}}
    then        : one block of N little-endian float64 values per column,
                  in header order.  Missing values are stored as NaN.
"""
from __future__ import annotations

import json
import os
import struct
from typing import Dict, Iterable, List, Optional

import numpy as np

MAGIC = b"WBSAE01\n"


class SaeFile:
    """Read-only handle on a wbsae column-store file (census or ydump)."""

    def __init__(self, path: str):
        self.path = str(path)
        if not os.path.exists(self.path):
            raise FileNotFoundError(f"{self.path} not found, please verify")
        with open(self.path, "rb") as fh:
            magic = fh.read(8)
            if magic != MAGIC:
                raise ValueError(f"{self.path} is not a wbsae data file")
            (hlen,) = struct.unpack("<Q", fh.read(8))
            header = json.loads(fh.read(hlen).decode("utf-8"))
        self.header = header
        self.nrow: int = int(header["nrow"])
        self.columns: List[str] = list(header["columns"])
        self.kind: str = header.get("kind", "census")
        self.meta: Dict = header.get("meta", {})
        self._offset = 16 + hlen

    def __contains__(self, name: str) -> bool:
        return name in self.columns

    def col(self, name: str) -> np.ndarray:
        """Return one column as a float64 array (read straight from disk)."""
        if name not in self.columns:
            raise KeyError(f"Variable {name} not found in {self.path}")
        j = self.columns.index(name)
        with open(self.path, "rb") as fh:
            fh.seek(self._offset + j * self.nrow * 8)
            return np.fromfile(fh, dtype="<f8", count=self.nrow).astype(float)

    def cols(self, names: Iterable[str]) -> np.ndarray:
        names = list(names)
        if not names:
            return np.empty((self.nrow, 0))
        return np.column_stack([self.col(n) for n in names])

    def check_vars(self, names: Iterable[str]) -> None:
        missing = [n for n in names if n not in self.columns]
        if missing:
            raise KeyError("Variables missing from the target dataset: " + ", ".join(missing))


class SaeWriter:
    """Streaming writer: header first, then columns appended one at a time."""

    def __init__(self, path: str, nrow: int, columns: List[str], kind: str = "census",
                 meta: Optional[Dict] = None):
        self.path = str(path)
        self.nrow = int(nrow)
        self.columns = list(columns)
        self._written = 0
        header = {"format": "wbsae", "version": 1, "kind": kind, "nrow": self.nrow,
                  "columns": self.columns, "meta": meta or {}}
        hb = json.dumps(header).encode("utf-8")
        self._fh = open(self.path, "wb")
        self._fh.write(MAGIC)
        self._fh.write(struct.pack("<Q", len(hb)))
        self._fh.write(hb)

    def write(self, values) -> None:
        v = np.asarray(values, dtype="<f8").reshape(-1)
        if v.shape[0] != self.nrow:
            raise ValueError(f"column has {v.shape[0]} rows, expected {self.nrow}")
        if self._written >= len(self.columns):
            raise ValueError("more columns written than declared in the header")
        v.tofile(self._fh)
        self._written += 1

    def close(self) -> None:
        if self._fh is not None:
            self._fh.close()
            self._fh = None
            if self._written != len(self.columns):
                raise ValueError(f"{self.path}: {self._written} of {len(self.columns)} columns written")

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
