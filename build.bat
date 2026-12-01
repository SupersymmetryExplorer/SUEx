@echo off
setlocal

:: Compiler and flags
set CXX=g++
:: set CXXFLAGS=-O2 -Wall -std=c++17

:: Target executable
set TARGET=susy.exe
set OBJDIR=obj

:: Source and object files
set SOURCES=susy.c spectrum_solver.cpp variables.cpp boundary_conditions.cpp mssm_rge.cpp qcd_running.cpp gaugino.cpp sfermion.cpp higgs.cpp ewsb.cpp electroweak.cpp fermion_corrections.cpp observables.cpp b_to_s_gamma.cpp loop_integrals.cpp ode_solver.cpp numericx.cpp complex.cpp readwrite.cpp
set OBJECTS=%OBJDIR%\susy.o %OBJDIR%\spectrum_solver.o %OBJDIR%\variables.o %OBJDIR%\boundary_conditions.o %OBJDIR%\mssm_rge.o %OBJDIR%\qcd_running.o %OBJDIR%\gaugino.o %OBJDIR%\sfermion.o %OBJDIR%\higgs.o %OBJDIR%\ewsb.o %OBJDIR%\electroweak.o %OBJDIR%\fermion_corrections.o %OBJDIR%\observables.o %OBJDIR%\b_to_s_gamma.o %OBJDIR%\loop_integrals.o %OBJDIR%\ode_solver.o %OBJDIR%\numericx.o %OBJDIR%\complex.o %OBJDIR%\readwrite.o

if not exist "%OBJDIR%" mkdir "%OBJDIR%"

echo.
echo Compiling source files...
for %%F in (%SOURCES%) do (
    echo Compiling %%F...
    %CXX% %CXXFLAGS% -c %%F -o "%OBJDIR%\%%~nF.o"
    if errorlevel 1 goto :error
)

echo.
echo Linking %TARGET%...
%CXX% -o %TARGET% %OBJECTS%
if errorlevel 1 goto :error

echo.
echo Build successful!
goto :eof

:error
echo.
echo Build failed!
exit /b 1
