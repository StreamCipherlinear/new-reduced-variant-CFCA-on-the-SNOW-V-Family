@echo off
rem Builds the nine programs. Sources sit next to this file, binaries go to bin\.
call "C:\Program Files\Microsoft Visual Studio\2022\Professional\VC\Auxiliary\Build\vcvars64.bat" >nul 2>&1
cd /d "%~dp0"
if not exist bin mkdir bin
set OPTS=/O2 /EHsc /nologo /std:c++17
for %%P in (cn1cn2 cn3 cor_con cor_traverse_xi Q2_Verify_proposition1 Q3_Verify_conditional_correlation_two_mode Q4_Recover_initial_state) do (
  cl %OPTS% /Fo:"bin\%%P.obj" /Fe:"bin\vG2_%%P.exe" "%%P.cpp" >> build.log 2>&1 || exit /b 1
)
rem The two Q1 programs use OpenMP.
cl %OPTS% /openmp:llvm /Fo:"bin\Q1c.obj" /Fe:"bin\vG2_Q1_classical.exe" "Q1_KL_n2n3_classical.cpp" >> build.log 2>&1 || exit /b 1
cl %OPTS% /openmp:llvm /Fo:"bin\Q1k.obj" /Fe:"bin\vG2_Q1_conditional.exe" "Q1_KL_n2n3_conditional.cpp" >> build.log 2>&1 || exit /b 1
exit /b 0
