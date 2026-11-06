"""Target (census) data access shared by the simulation routines."""
from __future__ import annotations

from typing import Dict, Iterable, List, Optional, Sequence

import numpy as np

from ._io import SaeFile, SaeWriter
from ._utils import as_list, group_codes


class Census:
    """Masked view of a census file.

    ``varinmodel`` variables define the mask (rows with any missing value are
    dropped, Mata ``_fdatamark``); every other column requested later is
    returned for the same rows.  Rows keep the (area, uniqid) order used by
    ``data_import``."""

    def __init__(self, path: str, varinmodel: Sequence[str], area: str, extra: Iterable[str] = ()):
        self.file = SaeFile(path)
        varinmodel = list(dict.fromkeys(as_list(varinmodel)))
        self.file.check_vars(varinmodel + [area] + [e for e in extra if e])
        N = self.file.nrow
        if N == 0:
            raise ValueError("Your target dataset has no observations, please check")
        mask = np.ones(N, dtype=bool)
        for v in varinmodel:
            mask &= ~np.isnan(self.file.col(v))
        self.mask = mask
        self.N_all = N
        self.area = self.file.col(area)[mask]
        if np.any(np.diff(self.area) < 0):
            order = np.argsort(self.area, kind="stable")
            self._order = order
            self.area = self.area[order]
        else:
            self._order = None
        self.codes, self.area_ids, self.starts = group_codes(self.area)
        self.n = self.area.shape[0]
        self._cache: Dict[str, np.ndarray] = {}

    def col(self, name: str) -> np.ndarray:
        if name not in self._cache:
            v = self.file.col(name)[self.mask]
            if self._order is not None:
                v = v[self._order]
            self._cache[name] = v
        return self._cache[name]

    def mat(self, names: Sequence[str]) -> Optional[np.ndarray]:
        names = as_list(names)
        if not names:
            return None
        return np.column_stack([self.col(n) for n in names])


class YdumpWriter:
    """Writes simulated welfare vectors in the ydump layout of the Stata package:
    _ByID, _ID, _WEIGHT, _YHAT1.._YHATk, addvars..."""

    def __init__(self, path: str, census: Census, weight: str, nsim: int, addvars: Sequence[str] = (),
                 meta: Optional[dict] = None):
        self.addvars = list(dict.fromkeys(as_list(addvars)))
        cols = ["_ByID", "_ID", "_WEIGHT"] + [f"_YHAT{i}" for i in range(1, nsim + 1)] + self.addvars
        m = {"nsim": nsim}
        m.update(meta or {})
        self.census = census
        self.w = SaeWriter(path, census.n, cols, kind="ydump", meta=m)
        self.w.write(np.ones(census.n))
        self.w.write(census.area)
        self.w.write(census.col(weight))

    def add(self, y: np.ndarray) -> None:
        self.w.write(y)

    def close(self) -> None:
        for v in self.addvars:
            self.w.write(self.census.col(v))
        self.w.close()


def match_area_effects(census_ids: np.ndarray, survey_ids: np.ndarray, mean: np.ndarray, var: np.ndarray,
                       default_var: float):
    """For every census area return (mean, var) of the location effect: survey
    values when the area is sampled, (0, default_var) otherwise (``_ebcensus4``)."""
    m = np.zeros(census_ids.shape[0])
    v = np.full(census_ids.shape[0], float(default_var))
    if survey_ids.size:
        pos = np.searchsorted(survey_ids, census_ids)
        pos = np.clip(pos, 0, survey_ids.size - 1)
        hit = survey_ids[pos] == census_ids
        m[hit] = mean[pos[hit]]
        v[hit] = var[pos[hit]]
    return m, v
