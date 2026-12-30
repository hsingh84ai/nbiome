@echo off
rem Starts Nbiome on Windows: double-click this file, or run start.bat in a terminal.
rem Uses the Node.js on this computer if it is 22.12 or later. Otherwise it downloads Node.js from nodejs.org into
rem the folder .node\ next to this file, checks its SHA-256, and uses it from there. Nothing is installed
rem system-wide; delete .node\ to remove it. start.mjs then installs the app's packages, builds the app and opens it.
setlocal
cd /d "%~dp0"
set "NODE_VERSION=24.21.0"
set "CHECK=const [a, b] = process.versions.node.split('.').map(Number); process.exit(a > 22 || (a === 22 && b >= 12) ? 0 : 1)"

where node >nul 2>nul && node -e "%CHECK%" && goto run

set "ARCH=x64"
set "SUM=158f7685b44de51f6c0df1d153526cbcd3e1bc739a8dfc607721cef75de9e541"
if /i "%PROCESSOR_ARCHITECTURE%"=="ARM64" set "ARCH=arm64"
if /i "%PROCESSOR_ARCHITECTURE%"=="ARM64" set "SUM=8779b1bde1d39f8d420e3b57aa657b39891af434d3de44a919044cec06785921"
set "NAME=node-v%NODE_VERSION%-win-%ARCH%"
if exist ".node\%NAME%\node.exe" goto local

echo Node.js 22.12 or later was not found. Downloading Node.js %NODE_VERSION% into .node\ (this folder only)
if not exist .node mkdir .node
curl.exe -fL --proto =https -o ".node\%NAME%.zip" "https://nodejs.org/dist/v%NODE_VERSION%/%NAME%.zip" || goto failed
set "GOT="
for /f "usebackq delims=" %%h in (`powershell -NoProfile -Command "(Get-FileHash -Algorithm SHA256 -LiteralPath '.node\%NAME%.zip').Hash.ToLower()"`) do set "GOT=%%h"
if not "%GOT%"=="%SUM%" (
  del ".node\%NAME%.zip"
  echo The downloaded file does not have the expected SHA-256. It was deleted and nothing was started.
  goto failed
)
tar.exe -xf ".node\%NAME%.zip" -C .node || goto failed
del ".node\%NAME%.zip"

:local
set "PATH=%CD%\.node\%NAME%;%PATH%"

:run
node start.mjs
if errorlevel 1 goto failed
goto :eof

:failed
echo.
echo Nbiome did not start. See the message above.
pause
exit /b 1
