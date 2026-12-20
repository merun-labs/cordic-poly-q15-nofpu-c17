@echo off
setlocal
cl /nologo /O2 /std:c17 /W4 /WX /c cordic_q15_tu.c /Focordic_q15_tu.obj
if errorlevel 1 exit /b 1
cl /nologo /O2 /std:c17 /W4 /WX /fp:precise /c cordic_bench.c /Focordic_bench.obj
if errorlevel 1 exit /b 1
link /nologo /out:cordic_bench.exe cordic_q15_tu.obj cordic_bench.obj
if errorlevel 1 exit /b 1
echo Build OK: cordic_bench.exe
cordic_bench.exe
