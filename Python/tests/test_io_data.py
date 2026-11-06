import numpy as np
import pandas as pd
import pytest

import wbsae
from wbsae._io import SaeFile, SaeWriter


def test_roundtrip(tmp_path):
    p = str(tmp_path / "f.wbsae")
    a, b = np.arange(5.0), np.array([1.0, np.nan, 3.0, 4.0, 5.0])
    with SaeWriter(p, 5, ["a", "b"], meta={"k": 1}) as w:
        w.write(a)
        w.write(b)
    f = SaeFile(p)
    assert f.columns == ["a", "b"] and f.nrow == 5 and f.meta == {"k": 1}
    np.testing.assert_array_equal(f.col("a"), a)
    assert np.isnan(f.col("b")[1])
    assert f.cols(["b", "a"]).shape == (5, 2)
    with pytest.raises(KeyError):
        f.col("zz")


def test_writer_checks(tmp_path):
    p = str(tmp_path / "g.wbsae")
    w = SaeWriter(p, 3, ["a"])
    with pytest.raises(ValueError):
        w.write(np.arange(4.0))
    w.write(np.arange(3.0))
    with pytest.raises(ValueError):
        w.write(np.arange(3.0))
    w.close()
    with pytest.raises(ValueError):
        SaeWriter(str(tmp_path / "h.wbsae"), 3, ["a", "b"]).close()


def test_bad_file(tmp_path):
    p = tmp_path / "bad.bin"
    p.write_bytes(b"not a file at all")
    with pytest.raises(ValueError):
        SaeFile(str(p))
    with pytest.raises(FileNotFoundError):
        SaeFile(str(tmp_path / "missing"))


def test_data_import_sorted(tmp_path):
    df = pd.DataFrame({"area": [2, 1, 2, 1], "id": [2, 2, 1, 1], "z": [4.0, 3, 2, 1], "a": [1.0, 2, 3, 4]})
    p = str(tmp_path / "c.wbsae")
    wbsae.data_import(df, ["z", "a"], "area", "id", p)
    f = SaeFile(p)
    assert f.columns == ["a", "area", "id", "z"]          # alphabetical as in Stata
    np.testing.assert_array_equal(f.col("area"), [1, 1, 2, 2])
    np.testing.assert_array_equal(f.col("id"), [1, 2, 1, 2])
    np.testing.assert_array_equal(f.col("z"), [1, 3, 2, 4])
    back = wbsae.read_census(p)
    assert list(back.columns) == f.columns


def test_data_import_errors(tmp_path):
    df = pd.DataFrame({"area": [1, 1], "id": [1, 1], "z": [1.0, 2.0]})
    with pytest.raises(ValueError):
        wbsae.data_import(df, ["z"], "area", "id", str(tmp_path / "x"))
    df2 = pd.DataFrame({"area": ["a", "b"], "id": [1, 2], "z": [1.0, 2.0]})
    with pytest.raises(TypeError):
        wbsae.data_import(df2, ["z"], "area", "id", str(tmp_path / "y"))
    with pytest.raises(KeyError):
        wbsae.data_import(df.assign(id=[1, 2]), ["nope"], "area", "id", str(tmp_path / "z"))


def test_data_import_from_files(tmp_path):
    df = pd.DataFrame({"area": [1, 2], "id": [1, 2], "z": [1.0, 2.0]})
    for ext in ("csv", "dta", "parquet"):
        src = str(tmp_path / f"d.{ext}")
        if ext == "csv":
            df.to_csv(src, index=False)
        elif ext == "dta":
            df.to_stata(src, write_index=False)
        else:
            try:
                df.to_parquet(src)
            except Exception:
                continue
        out = wbsae.data_import(src, ["z"], "area", "id", str(tmp_path / f"o_{ext}.wbsae"))
        np.testing.assert_array_equal(SaeFile(out).col("z"), [1, 2])


def test_data_export(tmp_path):
    p = str(tmp_path / "yd.wbsae")
    cols = ["_ByID", "_ID", "_WEIGHT", "_YHAT1", "_YHAT2", "_YHAT3", "v"]
    with SaeWriter(p, 4, cols, kind="ydump") as w:
        for j in range(len(cols)):
            w.write(np.full(4, float(j)))
    d = wbsae.data_export(p, prefix="sim_")
    assert list(d.columns) == ["_ByID", "_ID", "_WEIGHT", "sim_1", "sim_2", "sim_3", "v"]
    parts = wbsae.data_export(p, numfiles=3, datasave=str(tmp_path / "out.csv"))
    assert [len(x.columns) for x in parts] == [2, 2, 3]
    assert (tmp_path / "out_1.csv").exists() and (tmp_path / "out_3.csv").exists()
    wbsae.data_export(p, datasave=str(tmp_path / "all.dta"))
    assert pd.read_stata(str(tmp_path / "all.dta")).shape == (4, 7)
    with pytest.raises(ValueError):
        wbsae.data_export(p, numfiles=10)
