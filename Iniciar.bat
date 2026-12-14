@echo off
cd /d "%~dp0"
where py >nul 2>nul || (echo Instale o Python em https://www.python.org/downloads/ & pause & exit /b 1)
py -c "import openpyxl" 2>nul || py -m pip install -r requirements.txt
py genesec.py
if errorlevel 1 pause
