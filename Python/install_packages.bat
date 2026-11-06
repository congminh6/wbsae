@echo off
rem Install everything the Python port needs. Run once from any folder:
rem     D:\Minh\sae_new\Python\install_packages.bat
rem Installs numpy, scipy, pandas, matplotlib, pytest, statsmodels and the wbsae package (editable).
python -m pip install --upgrade pip
python -m pip install -e "%~dp0.[test]" matplotlib
python -c "import wbsae; print('wbsae', wbsae.__version__, 'installed')"
