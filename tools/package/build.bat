@echo off 
setlocal

if NOT DEFINED cmake_bin (
    set cmake_bin="C:\Program Files\Microsoft Visual Studio\2022\Community\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe"
)

if NOT DEFINED QT_LIB_PATH (
    set QT_LIB_PATH=C:/Qt/6.5.3/msvc2019_64
    set deployqtExe=C:/Qt/6.5.3/msvc2019_64/bin/windeployqt.exe
)

set build_type=%1

if "%build_type%" == "" (
    set build_type=Release
)


set script_dir=%~dp0
set source_dir=%script_pakcage_dir%..\..\
call %script_dir%setup.bat %build_type%
set build_dir=%script_dir%deploy
rd /S /Q %build_dir%
if not exist %build_dir% md %build_dir%


set PATH=%QT_LIB_PATH%;%PATH% 

call %cmake_bin% -DCMAKE_BUILD_TYPE:STRING=%build_type% -DCMAKE_EXPORT_COMPILE_COMMANDS:BOOL=TRUE -DQT6=on  --no-warn-unused-cli -S%source_dir% -B%build_dir%

call %cmake_bin%  --build %build_dir% --config %build_type%  -j20 
echo "Build done"

call %cmake_bin% --install %build_dir%  --strip --config %build_type%

xcopy /E /I /Y %source_dir%\config %build_dir%\install\%build_type%\bin\config

cd %build_dir%\install\%build_type%\bin
echo %deployqtExe% 
call %deployqtExe% ./

endlocal
