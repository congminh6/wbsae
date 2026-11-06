"""Python port of 00.Master_tex.do: runs scripts 1-5 in order (each writes its own log).

1_create_data.py is skipped when Stata's survey.dta / census.dta are found in SAEDATA."""
import runpy
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from _common import SAEDATA  # noqa: E402

scripts = ["2_model_fit_ell_example.py", "3_model_fit_H3EB_example.py", "4_model_fit_remlEB_example.py",
           "5_model_fit_reml2EB_example.py"]
if not ((SAEDATA / "survey.dta").exists() and (SAEDATA / "census.dta").exists()):
    scripts.insert(0, "1_create_data.py")
for f in scripts:
    runpy.run_path(str(HERE / f), run_name="__main__")
