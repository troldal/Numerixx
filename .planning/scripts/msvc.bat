@echo off
rem Builds and tests one MSVC preset (cl or clang-cl) inside the MSVC environment, which a plain shell lacks.
rem Usage: msvc.bat <preset> [ctest -R regex, or "" for the full suite] [fresh]
rem    or: msvc.bat <preset> lint <lint_full or lint_cppcheck>   (the static analysis alone)
rem "fresh" reconfigures first: after a Visual Studio update the cache may name a compiler that is gone.
call "C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat" >nul || exit /b 1
if not defined CPM_SOURCE_CACHE set CPM_SOURCE_CACHE=C:/cpm
cd /d "%~dp0..\.."
set CMAKE="C:\Program Files\CMake\bin\cmake.exe"
set CTEST="C:\Program Files\CMake\bin\ctest.exe"
if "%~2"=="lint" goto lint
if "%~3"=="fresh" (%CMAKE% --preset %1 --fresh >nul || exit /b 1)
if not exist "build\%1\CMakeCache.txt" (%CMAKE% --preset %1 >nul || exit /b 1)
%CMAKE% --build --preset %1 || exit /b 1
if "%~2"=="" (%CTEST% --preset %1) else (%CTEST% --preset %1 --no-tests=error -R %2)
exit /b %ERRORLEVEL%

:lint
%CMAKE% --build --preset %1 --target %3
exit /b %ERRORLEVEL%
