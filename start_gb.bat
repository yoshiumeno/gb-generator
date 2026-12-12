@echo off
cd /d "%~dp0"
python gb_gui.py
if errorlevel 1 pause
